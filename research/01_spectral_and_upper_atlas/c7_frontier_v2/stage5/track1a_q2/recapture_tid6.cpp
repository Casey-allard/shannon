// Exact deterministic replay of port_rich_crystal_hunt.cpp tid=6 to save the |S1|=11,13,15 367-crystals!
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr int N5 = 16807;
static constexpr int DEG = 242;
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
struct PortRichState {
    uint8_t inS[N5]; uint16_t deg[N5]; std::vector<int> S; int pos[N5]; int n_s1, n_s2;
    void init(const std::vector<int> &init_S) {
        memset(inS, 0, sizeof(inS)); memset(deg, 0, sizeof(deg)); memset(pos, -1, sizeof(pos));
        S.clear(); n_s1 = 0; n_s2 = 0;
        for (int v : init_S) add_v(v);
    }
    inline void add_v(int v) {
        if (deg[v] == 1) n_s1--; else if (deg[v] == 2) n_s2--;
        inS[v] = 1; pos[v] = (int)S.size(); S.push_back(v);
        for (int k = 0; k < DEG; ++k) {
            int u = g_adj[v][k];
            uint16_t old = deg[u]++;
            if (!inS[u]) {
                if (old == 0) n_s1++;
                else if (old == 1) { n_s1--; n_s2++; }
                else if (old == 2) n_s2--;
            }
        }
    }
    inline void rem_v(int v) {
        inS[v] = 0;
        int idx = pos[v], last = S.back();
        S[idx] = last; pos[last] = idx; S.pop_back(); pos[v] = -1;
        if (deg[v] == 1) n_s1++; else if (deg[v] == 2) n_s2++;
        for (int k = 0; k < DEG; ++k) {
            int u = g_adj[v][k];
            uint16_t old = deg[u]--;
            if (!inS[u]) {
                if (old == 1) n_s1--;
                else if (old == 2) { n_s2--; n_s1++; }
                else if (old == 3) n_s2++;
            }
        }
    }
};

int main() {
    init_graph();
    std::string dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2";
    auto X0 = load_vec(dir + "/base_X.txt");
    int tid = 6;
    std::mt19937_64 rng(0x123456789abcdefULL ^ ((uint64_t)tid * 0x9e3779b97f4a7c15ULL));
    PortRichState st;
    int target_sz = 367;
    auto reset = [&]() {
        st.init(X0);
        int k = 4 + (rng() % 20);
        for (int i = 0; i < k && !st.S.empty(); ++i) st.rem_v(st.S[rng() % st.S.size()]);
        for (int u = 0; u < N5; ++u) if (!st.inS[u] && st.deg[u] == 0) st.add_v(u);
    };
    double W_sz = 180.0, W_s1 = 16.0, W_s2 = 0.6, T_hot = 125.0, T_cold = 4.0;
    auto sc_fn = [&]() -> double {
        int eff_sz = std::min((int)st.S.size(), target_sz);
        return W_sz * eff_sz + W_s1 * st.n_s1 + W_s2 * st.n_s2;
    };
    reset();
    double cur = sc_fn();
    std::vector<int> free_v; free_v.reserve(256);
    int best_s1 = 10;
    int saved = 0;
    for (uint64_t step = 1; step <= 90000000ULL; ++step) {
        if (step % 100000 == 0) { reset(); cur = sc_fn(); }
        double cyc = (double)(step % 12000) / 12000.0;
        double T = T_cold + (T_hot - T_cold) * 0.5 * (1.0 + std::cos(6.2831853 * cyc));
        int mv = rng() % 100;
        if (mv < 65 && !st.S.empty()) {
            int v = st.S[rng() % st.S.size()];
            st.rem_v(v);
            free_v.clear();
            for (int k = 0; k < DEG; ++k) {
                int u = g_adj[v][k];
                if (!st.inS[u] && st.deg[u] == 0) free_v.push_back(u);
            }
            if (free_v.empty()) {
                double ns = sc_fn();
                if ((int)st.S.size() >= target_sz - 3 &&
                    (ns >= cur || std::generate_canonical<double, 24>(rng) < std::exp((ns - cur) / T))) {
                    cur = ns;
                } else st.add_v(v);
            } else {
                int u1 = free_v[rng() % free_v.size()];
                st.add_v(u1);
                int u2 = -1;
                for (int cand : free_v) if (cand != u1 && !st.inS[cand] && st.deg[cand] == 0) { u2 = cand; break; }
                if (u2 >= 0) st.add_v(u2);
                double ns = sc_fn();
                if (ns >= cur || std::generate_canonical<double, 24>(rng) < std::exp((ns - cur) / T)) {
                    cur = ns;
                } else {
                    if (u2 >= 0) st.rem_v(u2);
                    st.rem_v(u1); st.add_v(v);
                }
            }
        } else if (mv < 85 && (int)st.S.size() < target_sz) {
            int start_u = rng() % N5, added = -1;
            for (int j = 0; j < 400; ++j) {
                int u = (start_u + j) % N5;
                if (!st.inS[u] && st.deg[u] == 0) { added = u; break; }
            }
            if (added >= 0) { st.add_v(added); cur = sc_fn(); }
        } else if (!st.S.empty()) {
            int v = st.S[rng() % st.S.size()];
            int u_ins = -1;
            for (int tr = 0; tr < 30; ++tr) {
                int cand = g_adj[v][rng() % DEG];
                if (!st.inS[cand] && st.deg[cand] == 2) { u_ins = cand; break; }
            }
            if (u_ins >= 0) {
                int bl[2], nb = 0;
                for (int k = 0; k < DEG && nb < 2; ++k) if (st.inS[g_adj[u_ins][k]]) bl[nb++] = g_adj[u_ins][k];
                if (nb == 2) {
                    st.rem_v(bl[0]); st.rem_v(bl[1]); st.add_v(u_ins);
                    int u2 = -1;
                    for (int bi = 0; bi < 2 && u2 < 0; ++bi)
                        for (int k = 0; k < DEG; ++k) {
                            int w = g_adj[bl[bi]][k];
                            if (w != bl[0] && w != bl[1] && !st.inS[w] && st.deg[w] == 0) { u2 = w; break; }
                        }
                    if (u2 >= 0) st.add_v(u2);
                    double ns = sc_fn();
                    if (ns >= cur || std::generate_canonical<double, 24>(rng) < std::exp((ns - cur) / T)) {
                        cur = ns;
                    } else {
                        if (u2 >= 0) st.rem_v(u2);
                        st.rem_v(u_ins); st.add_v(bl[0]); st.add_v(bl[1]);
                    }
                }
            }
        }
        if ((int)st.S.size() >= 367 && st.n_s1 > best_s1) {
            best_s1 = st.n_s1;
            saved++;
            std::vector<int> Ss = st.S; std::sort(Ss.begin(), Ss.end());
            std::string fn = dir + "/CRYSTAL367_tid6_s1_" + std::to_string(st.n_s1) + "_s2_" + std::to_string(st.n_s2) + ".txt";
            std::ofstream out(fn);
            for (int u : Ss) out << u << "\n";
            printf("[RECAPTURE step=%llu] SAVED %s (|I|=%zu, |S1|=%d, |S2|=%d)\n",
                   (unsigned long long)step, fn.c_str(), Ss.size(), st.n_s1, st.n_s2);
            fflush(stdout);
        }
    }
    printf("[RECAPTURE DONE] best_s1=%d saved=%d\n", best_s1, saved);
    return 0;
}
