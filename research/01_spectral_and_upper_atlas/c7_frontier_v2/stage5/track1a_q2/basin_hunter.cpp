// Stage 5 Track 1A — C367_B New-Basin & Multi-Basin 367/368 Crystal Explorer!
// Explores directly INSIDE the newly discovered C367_B basin (|S1|=15, |S2|=228, d_H=104 from ref367)
// AND fresh scratch basins, targeting:
//   (1) |I| >= 368 (instant global breakthrough!),
//   (2) |I| == 367 with |S1| >= 16..25+ OR exact b_2side >= 11,
//   (3) ANY non-ref367 367-crystal with nontrivial symmetry |Aut| >= 2!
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
static int g_adj[N5][DEG];
static uint8_t g_coords[N5][5];
static uint8_t g_sub7[7][7];

inline int encode5(int c0, int c1, int c2, int c3, int c4) {
    return c0 * 2401 + c1 * 343 + c2 * 49 + c3 * 7 + c4;
}
inline int sub5(int a, int b) {
    const uint8_t *ca = g_coords[a], *cb = g_coords[b];
    return g_sub7[ca[0]][cb[0]] * 2401 + g_sub7[ca[1]][cb[1]] * 343 +
           g_sub7[ca[2]][cb[2]] * 49 + g_sub7[ca[3]][cb[3]] * 7 + g_sub7[ca[4]][cb[4]];
}
void init_graph() {
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j) g_sub7[i][j] = (uint8_t)((i - j + 7) % 7);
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

// Compute exact |Aut(S)| inside D_7 wr S_5 (3840 linear maps mod centroid)!
int compute_aut_order(const std::vector<int> &S) {
    if (S.size() != 367) return 1;
    auto canon_of = [&](const std::vector<int> &pts) {
        int s[5] = {0,0,0,0,0};
        for (int v : pts) for (int i=0;i<5;++i) s[i] += g_coords[v][i];
        int sh = encode5((s[0]*5)%7, (s[1]*5)%7, (s[2]*5)%7, (s[3]*5)%7, (s[4]*5)%7);
        std::vector<int> c; c.reserve(367);
        for (int v : pts) c.push_back(sub5(v, sh));
        std::sort(c.begin(), c.end());
        return c;
    };
    auto base_c = canon_of(S);
    int cnt = 0;
    std::array<int,5> perm = {0,1,2,3,4};
    do {
        for (int mask = 0; mask < 32; ++mask) {
            int sgn[5];
            for (int i = 0; i < 5; ++i) sgn[i] = ((mask >> i) & 1) ? 6 : 1;
            std::vector<int> pts; pts.reserve(367);
            for (int v : S) {
                const uint8_t *c = g_coords[v];
                pts.push_back(encode5((c[perm[0]]*sgn[0])%7, (c[perm[1]]*sgn[1])%7,
                                      (c[perm[2]]*sgn[2])%7, (c[perm[3]]*sgn[3])%7,
                                      (c[perm[4]]*sgn[4])%7));
            }
            if (canon_of(pts) == base_c) cnt++;
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
    return cnt;
}

struct State {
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

int main(int argc, char **argv) {
    init_graph();
    int run_secs = (argc > 1) ? std::atoi(argv[1]) : 160;
    std::string dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2";
    auto C367B = load_vec(dir + "/CRYSTAL367_tid6_s1_15_s2_228.txt");
    auto Xref = load_vec(dir + "/base_X.txt");

    std::atomic<int> max_sz{367}, max_s1{15}, max_aut{1}, saved_n{0};
    std::unordered_set<uint64_t> seen;
    auto t_start = std::chrono::steady_clock::now();

    printf("[BASIN-HUNTER] Exploring C367_B (|S1|=15) + scratch basins for %ds on %d threads...\n",
           run_secs, omp_get_max_threads());
    fflush(stdout);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(0xFEEDFACE11223344ULL ^ ((uint64_t)tid * 0x9e3779b97f4a7c15ULL));
        State st;

        // Half threads explore C367_B's basin gently & deeply (never reset out of basin!), half hunt fresh basins!
        bool stay_in_B = (tid < 5);

        auto reset = [&]() {
            if (stay_in_B) {
                st.init(C367B);
                int k = 1 + (rng() % (4 + 4 * tid));
                for (int i = 0; i < k && !st.S.empty(); ++i) st.rem_v(st.S[rng() % st.S.size()]);
            } else {
                std::vector<int> e; st.init(e);
            }
            std::vector<int> perm(N5); std::iota(perm.begin(), perm.end(), 0);
            std::shuffle(perm.begin(), perm.end(), rng);
            for (int u : perm) if (!st.inS[u] && st.deg[u] == 0) st.add_v(u);
        };

        double W_sz = 230.0;
        double W_s1 = 15.0 + 3.0 * (tid % 3);
        double W_s2 = 0.35;
        double T_hot = stay_in_B ? (45.0 + 25.0 * tid) : (100.0 + 30.0 * (tid % 3));
        double T_cold = 3.0;

        auto sc_fn = [&]() -> double {
            return W_sz * (int)st.S.size() + W_s1 * st.n_s1 + W_s2 * st.n_s2;
        };

        reset();
        double cur = sc_fn();
        uint64_t step = 0;
        std::vector<int> free_v; free_v.reserve(256);

        while (true) {
            if ((step & 4095) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (el >= run_secs) break;
                if (tid == 0 && (step % 524288 == 0) && step > 0) {
                    printf("[BASIN t=%.1fs] step=%llu | max|I|=%d max|S1|=%d max|Aut|=%d saved=%d\n",
                           el, (unsigned long long)step, max_sz.load(), max_s1.load(), max_aut.load(), saved_n.load());
                    fflush(stdout);
                }
            }
            step++;
            if (step % 250000 == 0) { reset(); cur = sc_fn(); }
            double cyc = (double)(step % 15000) / 15000.0;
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
                    if ((int)st.S.size() >= 364 &&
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
            } else if (mv < 82 && (int)st.S.size() < 368) {
                int st0 = rng() % N5, added = -1;
                for (int j = 0; j < 400; ++j) {
                    int u = (st0 + j) % N5;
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

            int sz = (int)st.S.size();
            if (sz >= 368 || (sz == 367 && st.n_s1 >= 15)) {
                std::vector<int> Ss = st.S; std::sort(Ss.begin(), Ss.end());
                uint64_t hsh = 1469598103934665603ULL;
                for (int u : Ss) hsh = (hsh ^ (uint64_t)u) * 1099511628211ULL;
                bool is_new = false;
                #pragma omp critical(seen_b)
                { is_new = seen.insert(hsh).second; }
                if (!is_new) continue;
                bool big = (sz >= 368) || (st.n_s1 > max_s1.load());
                int aut = (sz == 367 && (st.n_s1 >= 16 || big)) ? compute_aut_order(Ss) : 1;
                if (sz > max_sz.load()) max_sz.store(sz);
                if (st.n_s1 > max_s1.load()) max_s1.store(st.n_s1);
                if (aut > max_aut.load()) max_aut.store(aut);
                if (big || st.n_s1 >= 16 || aut >= 2) {
                    int sid = ++saved_n;
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                    #pragma omp critical(io_b)
                    {
                        printf("[BASIN-HIT#%d t=%.1fs tid=%d] |I|=%d |S1|=%d |S2|=%d |Aut|=%d %s\n",
                               sid, el, tid, sz, st.n_s1, st.n_s2, aut,
                               (sz >= 368) ? ">>> ALPHA >= 368 BREAKTHROUGH!! <<<" : "");
                        fflush(stdout);
                        if (sid <= 60 || sz >= 368 || aut >= 2) {
                            std::ofstream out(dir + "/BASIN367_" + std::to_string(sid) + "_sz" + std::to_string(sz) + "_s1_" + std::to_string(st.n_s1) + "_aut" + std::to_string(aut) + ".txt");
                            for (int u : Ss) out << u << "\n";
                        }
                    }
                }
            }
        }
    }
    printf("[BASIN DONE] max|I|=%d max|S1|=%d max|Aut|=%d saved=%d\n",
           max_sz.load(), max_s1.load(), max_aut.load(), saved_n.load());
    return 0;
}
