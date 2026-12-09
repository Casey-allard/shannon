// Phase 3B: Exact Incremental Fourier-U_d Spectral-Defect Simulated Annealing on C_7^{\boxtimes d}
// CPU-only (32-thread OpenMP), double-precision L1d incremental DFT over conjugate pairs in U_d.
// Target: d=5 (N=16,807, M=367 cold calibration & M=368 record strike) and
//         d=6 (N=117,649, M>=1110 melting & cold strikes).
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 fourier_ud_anneal.cpp -o $TMPDIR/scratch/fourier_ud_anneal

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        s = x;
        return x;
    }
    inline int next_int(int bound) {
        return static_cast<int>((next() >> 16) % static_cast<uint64_t>(bound));
    }
    inline double next_double() {
        return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0);
    }
};

struct ProblemData {
    int d = 5;
    int M = 367;
    int max_hw = 5;
    int N = 0;
    int DEG = 0;
    int K = 0;  // number of conjugate pairs in M \subset U_d
    double pow7d = 0.0;
    double theta1 = 0.0;
    double thetad = 0.0;

    std::vector<std::vector<uint8_t>> coords;  // N x d
    std::vector<int32_t> adj;                  // N x DEG flat CSR
    std::vector<std::vector<int8_t>> hops;     // L1 in {1,2}, Linf <= 2

    std::vector<std::vector<uint8_t>> modes;   // K x d
    std::vector<int> mode_hw;                  // K (Hamming weight 1..d)
    std::vector<double> wt;                    // K: 2 * fhat_d(xi) / (7^d * M)
    std::vector<uint8_t> phase;                // N x K: (xi . x) % 7
    double cos7[7]{};
    double sin7[7]{};

    inline bool is_adj(int u, int v) const {
        if (u == v) return false;
        const uint8_t* cu = coords[u].data();
        const uint8_t* cv = coords[v].data();
        for (int j = 0; j < d; ++j) {
            int df = static_cast<int>(cu[j]) - static_cast<int>(cv[j]);
            if (df < 0) df = -df;
            if (df > 3) df = 7 - df;
            if (df > 1) return false;
        }
        return true;
    }

    int encode(const std::vector<int>& c) const {
        int id = 0;
        for (int j = 0; j < d; ++j) id = id * 7 + c[j];
        return id;
    }
};

static ProblemData build_problem(int d, int M, int max_hw) {
    ProblemData pd;
    pd.d = d;
    pd.M = M;
    pd.max_hw = max_hw;
    pd.N = 1;
    pd.DEG = 1;
    for (int j = 0; j < d; ++j) {
        pd.N *= 7;
        pd.DEG *= 3;
    }
    pd.DEG -= 1;
    pd.pow7d = static_cast<double>(pd.N);

    const double pi = std::acos(-1.0);
    double c1 = std::cos(pi / 7.0);
    pd.theta1 = 7.0 * c1 / (1.0 + c1);
    pd.thetad = std::pow(pd.theta1, d);

    double fhat1[7];
    for (int k = 0; k < 7; ++k) {
        pd.cos7[k] = std::cos(-2.0 * pi * k / 7.0);
        pd.sin7[k] = std::sin(-2.0 * pi * k / 7.0);
        fhat1[k] = 1.0 + std::cos(2.0 * pi * k / 7.0) / c1;
    }
    fhat1[3] = 0.0;
    fhat1[4] = 0.0;

    // Vertex coordinates
    pd.coords.assign(pd.N, std::vector<uint8_t>(d, 0));
    for (int v = 0; v < pd.N; ++v) {
        int tmp = v;
        for (int j = d - 1; j >= 0; --j) {
            pd.coords[v][j] = static_cast<uint8_t>(tmp % 7);
            tmp /= 7;
        }
    }

    // Adjacency offsets in {-1, 0, 1}^d \ {0}
    std::vector<std::vector<int>> nbr_offs;
    int n_box = pd.DEG + 1;
    for (int mask = 0; mask < n_box; ++mask) {
        std::vector<int> off(d);
        int t = mask;
        bool nz = false;
        for (int j = d - 1; j >= 0; --j) {
            int r = (t % 3) - 1;
            off[j] = r;
            if (r != 0) nz = true;
            t /= 3;
        }
        if (nz) nbr_offs.push_back(off);
    }
    assert(static_cast<int>(nbr_offs.size()) == pd.DEG);

    pd.adj.resize(static_cast<size_t>(pd.N) * pd.DEG);
    #pragma omp parallel for schedule(static)
    for (int v = 0; v < pd.N; ++v) {
        int32_t* row = &pd.adj[static_cast<size_t>(v) * pd.DEG];
        for (int oi = 0; oi < pd.DEG; ++oi) {
            int id = 0;
            for (int j = 0; j < d; ++j) {
                int c = (static_cast<int>(pd.coords[v][j]) + nbr_offs[oi][j] + 7) % 7;
                id = id * 7 + c;
            }
            row[oi] = id;
        }
    }

    // L1 in {1, 2}, Linf <= 2 hops
    std::vector<int8_t> cur_hop(d, 0);
    int hop_tot = 1;
    for (int j = 0; j < d; ++j) hop_tot *= 5;
    for (int mask = 0; mask < hop_tot; ++mask) {
        int t = mask, l1 = 0;
        for (int j = d - 1; j >= 0; --j) {
            int r = (t % 5) - 2;
            cur_hop[j] = static_cast<int8_t>(r);
            l1 += std::abs(r);
            t /= 5;
        }
        if (l1 == 1 || l1 == 2) pd.hops.push_back(cur_hop);
    }

    // Canonical conjugate pairs in U_d = {0, 1, 2, 5, 6}^d \ {0} with hw <= max_hw
    const int allow[5] = {0, 1, 2, 5, 6};
    int pow5 = 1;
    for (int j = 0; j < d; ++j) pow5 *= 5;
    for (int mask = 1; mask < pow5; ++mask) {
        std::vector<uint8_t> xi(d);
        int t = mask, hw = 0;
        int first_nz = -1;
        for (int j = d - 1; j >= 0; --j) {
            xi[j] = static_cast<uint8_t>(allow[t % 5]);
            if (xi[j] != 0) hw++;
            t /= 5;
        }
        if (hw > max_hw) continue;
        for (int j = 0; j < d; ++j) {
            if (xi[j] != 0) {
                first_nz = xi[j];
                break;
            }
        }
        // Canonical representative of {xi, -xi mod 7}: first nonzero coord in {1, 2}
        if (first_nz != 1 && first_nz != 2) continue;
        double fh = 1.0;
        for (int j = 0; j < d; ++j) fh *= fhat1[xi[j]];
        pd.modes.push_back(xi);
        pd.mode_hw.push_back(hw);
        pd.wt.push_back(2.0 * fh / (pd.pow7d * static_cast<double>(M)));
    }
    pd.K = static_cast<int>(pd.modes.size());

    // Precompute phase table N x K
    pd.phase.resize(static_cast<size_t>(pd.N) * pd.K);
    #pragma omp parallel for schedule(static)
    for (int v = 0; v < pd.N; ++v) {
        uint8_t* row = &pd.phase[static_cast<size_t>(v) * pd.K];
        const uint8_t* cv = pd.coords[v].data();
        for (int m = 0; m < pd.K; ++m) {
            const uint8_t* xi = pd.modes[m].data();
            int acc = 0;
            for (int j = 0; j < d; ++j) acc += static_cast<int>(cv[j]) * static_cast<int>(xi[j]);
            row[m] = static_cast<uint8_t>(acc % 7);
        }
    }
    return pd;
}

struct ReplicaState {
    int N = 0;
    int M = 0;
    int K = 0;
    std::vector<uint8_t> in_S;
    std::vector<uint16_t> cnt;
    std::vector<int> S_list;
    std::vector<int> pos_in_S;
    std::vector<int> conf_S;      // S vertices with cnt[u] > 0
    std::vector<int> pos_in_conf; // -1 if not in conf_S
    std::vector<double> re;
    std::vector<double> im;
    int64_t E = 0;
    double Q = 0.0;

    void init_from_vertices(const ProblemData& pd, const std::vector<int>& verts) {
        N = pd.N;
        M = static_cast<int>(verts.size());
        K = pd.K;
        in_S.assign(N, 0);
        cnt.assign(N, 0);
        S_list = verts;
        pos_in_S.assign(N, -1);
        conf_S.clear();
        pos_in_conf.assign(N, -1);
        re.assign(K, 0.0);
        im.assign(K, 0.0);

        for (int i = 0; i < M; ++i) {
            int u = verts[i];
            assert(!in_S[u]);
            in_S[u] = 1;
            pos_in_S[u] = i;
            const int32_t* row = &pd.adj[static_cast<size_t>(u) * pd.DEG];
            for (int oi = 0; oi < pd.DEG; ++oi) {
                cnt[row[oi]]++;
            }
        }
        recompute_E_and_conf();
        recompute_fourier(pd);
    }

    void recompute_E_and_conf() {
        conf_S.clear();
        std::fill(pos_in_conf.begin(), pos_in_conf.end(), -1);
        int64_t sum_c = 0;
        for (int u : S_list) {
            if (cnt[u] > 0) {
                sum_c += cnt[u];
                pos_in_conf[u] = static_cast<int>(conf_S.size());
                conf_S.push_back(u);
            }
        }
        E = sum_c / 2;
    }

    void recompute_fourier(const ProblemData& pd) {
        std::fill(re.begin(), re.end(), 0.0);
        std::fill(im.begin(), im.end(), 0.0);
        for (int u : S_list) {
            const uint8_t* ph = &pd.phase[static_cast<size_t>(u) * K];
            for (int m = 0; m < K; ++m) {
                uint8_t p = ph[m];
                re[m] += pd.cos7[p];
                im[m] += pd.sin7[p];
            }
        }
        double q = 0.0;
        for (int m = 0; m < K; ++m) {
            q += pd.wt[m] * (re[m] * re[m] + im[m] * im[m]);
        }
        Q = q;
    }

    inline void add_conf(int w) {
        if (pos_in_conf[w] < 0) {
            pos_in_conf[w] = static_cast<int>(conf_S.size());
            conf_S.push_back(w);
        }
    }

    inline void rem_conf(int w) {
        int idx = pos_in_conf[w];
        if (idx >= 0) {
            int last = conf_S.back();
            conf_S[idx] = last;
            pos_in_conf[last] = idx;
            conf_S.pop_back();
            pos_in_conf[w] = -1;
        }
    }

    inline void add_vertex_raw(const ProblemData& pd, int v) {
        in_S[v] = 1;
        pos_in_S[v] = static_cast<int>(S_list.size());
        S_list.push_back(v);
        E += cnt[v];
        if (cnt[v] > 0) add_conf(v);
        const int32_t* row = &pd.adj[static_cast<size_t>(v) * pd.DEG];
        for (int oi = 0; oi < pd.DEG; ++oi) {
            int w = row[oi];
            if (cnt[w]++ == 0 && in_S[w]) add_conf(w);
        }
    }

    inline void remove_vertex_raw(const ProblemData& pd, int u) {
        int idx = pos_in_S[u];
        int last = S_list.back();
        S_list[idx] = last;
        pos_in_S[last] = idx;
        S_list.pop_back();
        pos_in_S[u] = -1;
        in_S[u] = 0;
        E -= cnt[u];
        rem_conf(u);
        const int32_t* row = &pd.adj[static_cast<size_t>(u) * pd.DEG];
        for (int oi = 0; oi < pd.DEG; ++oi) {
            int w = row[oi];
            if (--cnt[w] == 0 && in_S[w]) rem_conf(w);
        }
    }

    inline double compute_dQ(const ProblemData& pd, int u, int v) const {
        const uint8_t* pu = &pd.phase[static_cast<size_t>(u) * K];
        const uint8_t* pv = &pd.phase[static_cast<size_t>(v) * K];
        double dq = 0.0;
        for (int m = 0; m < K; ++m) {
            double dcos = pd.cos7[pv[m]] - pd.cos7[pu[m]];
            double dsin = pd.sin7[pv[m]] - pd.sin7[pu[m]];
            dq += pd.wt[m] * (2.0 * (re[m] * dcos + im[m] * dsin) + dcos * dcos + dsin * dsin);
        }
        return dq;
    }

    void apply_swap(const ProblemData& pd, int u, int v, bool update_fourier, double pre_dQ = 0.0) {
        // u leaves S, v enters S (note u != v)
        int dE = static_cast<int>(cnt[v]) - static_cast<int>(cnt[u]) - (pd.is_adj(u, v) ? 1 : 0);
        int idx = pos_in_S[u];
        S_list[idx] = v;
        pos_in_S[v] = idx;
        pos_in_S[u] = -1;
        in_S[u] = 0;
        in_S[v] = 1;
        rem_conf(u);

        const int32_t* ru = &pd.adj[static_cast<size_t>(u) * pd.DEG];
        for (int oi = 0; oi < pd.DEG; ++oi) {
            int w = ru[oi];
            if (--cnt[w] == 0 && in_S[w]) rem_conf(w);
        }
        const int32_t* rv = &pd.adj[static_cast<size_t>(v) * pd.DEG];
        for (int oi = 0; oi < pd.DEG; ++oi) {
            int w = rv[oi];
            if (cnt[w]++ == 0 && in_S[w]) add_conf(w);
        }
        if (cnt[v] > 0) add_conf(v);
        E += dE;

        if (update_fourier) {
            const uint8_t* pu = &pd.phase[static_cast<size_t>(u) * K];
            const uint8_t* pv = &pd.phase[static_cast<size_t>(v) * K];
            for (int m = 0; m < K; ++m) {
                re[m] += pd.cos7[pv[m]] - pd.cos7[pu[m]];
                im[m] += pd.sin7[pv[m]] - pd.sin7[pu[m]];
            }
            Q += pre_dQ;
        }
    }
};

static int64_t exact_edge_count(const ProblemData& pd, const std::vector<int>& verts) {
    int64_t edges = 0;
    int m = static_cast<int>(verts.size());
    for (int i = 0; i < m; ++i) {
        for (int j = i + 1; j < m; ++j) {
            if (verts[i] == verts[j]) edges += 1000000;
            else if (pd.is_adj(verts[i], verts[j])) edges++;
        }
    }
    return edges;
}

static void startup_selftest(const ProblemData& pd) {
    XorShift64 rng(20261208ULL);
    std::vector<int> perm(pd.N);
    std::iota(perm.begin(), perm.end(), 0);
    for (int i = 0; i < pd.M; ++i) {
        int j = i + rng.next_int(pd.N - i);
        std::swap(perm[i], perm[j]);
    }
    std::vector<int> init(perm.begin(), perm.begin() + pd.M);
    ReplicaState st;
    st.init_from_vertices(pd, init);
    int64_t e0 = exact_edge_count(pd, st.S_list);
    assert(st.E == e0);

    for (int step = 0; step < 1000; ++step) {
        int u = st.S_list[rng.next_int(st.M)];
        int v = rng.next_int(pd.N);
        while (st.in_S[v]) v = rng.next_int(pd.N);
        double dq = st.compute_dQ(pd, u, v);
        st.apply_swap(pd, u, v, true, dq);
    }
    int64_t e1 = exact_edge_count(pd, st.S_list);
    assert(st.E == e1);
    double q_inc = st.Q;
    st.recompute_fourier(pd);
    double q_ref = st.Q;
    double rel_err = std::abs(q_inc - q_ref) / std::max(1e-9, std::abs(q_ref));
    assert(rel_err < 1e-6);
    std::cout << "[Self-Test PASS] d=" << pd.d << " M=" << pd.M << " K=" << pd.K
              << " 1000 swaps: E_exact=" << e1 << " Q_rel_err=" << std::scientific << rel_err
              << std::fixed << std::endl;
}

// Extract maximal IS + greedy refill + (1,2)-swap polish from any state (does not mutate input if copied)
static std::vector<int> polish_to_independent_set(const ProblemData& pd, const ReplicaState& src, XorShift64& rng) {
    ReplicaState st = src;
    // 1. Greedy conflict stripping
    while (st.E > 0) {
        int best_c = -1;
        int best_u = -1;
        int ties = 0;
        for (int u : st.conf_S) {
            int c = static_cast<int>(st.cnt[u]);
            if (c > best_c) {
                best_c = c;
                best_u = u;
                ties = 1;
            } else if (c == best_c && rng.next_int(++ties) == 0) {
                best_u = u;
            }
        }
        assert(best_u >= 0);
        st.remove_vertex_raw(pd, best_u);
    }
    // 2. Random greedy refill of all free vertices
    std::vector<int> free_v;
    for (int x = 0; x < pd.N; ++x) {
        if (!st.in_S[x] && st.cnt[x] == 0) free_v.push_back(x);
    }
    for (int i = static_cast<int>(free_v.size()) - 1; i > 0; --i) {
        int j = rng.next_int(i + 1);
        std::swap(free_v[i], free_v[j]);
    }
    for (int x : free_v) {
        if (!st.in_S[x] && st.cnt[x] == 0) st.add_vertex_raw(pd, x);
    }
    // 3. 1-tight (1,2)-swap polish
    std::vector<int> best_IS = st.S_list;
    int misses = 0;
    for (int step = 0; step < 30000 && misses < 4000; ++step) {
        int v = rng.next_int(pd.N);
        if (st.in_S[v] || st.cnt[v] != 1) {
            misses++;
            continue;
        }
        const int32_t* rv = &pd.adj[static_cast<size_t>(v) * pd.DEG];
        int w = -1;
        for (int oi = 0; oi < pd.DEG; ++oi) {
            if (st.in_S[rv[oi]]) {
                w = rv[oi];
                break;
            }
        }
        if (w < 0) continue;
        // Check freed neighbors of w (other than v) when swapping w -> v
        st.remove_vertex_raw(pd, w);
        st.add_vertex_raw(pd, v);
        std::vector<int> newly_free;
        const int32_t* rw = &pd.adj[static_cast<size_t>(w) * pd.DEG];
        for (int oi = 0; oi < pd.DEG; ++oi) {
            int z = rw[oi];
            if (!st.in_S[z] && st.cnt[z] == 0) newly_free.push_back(z);
        }
        if (!newly_free.empty()) {
            for (int i = static_cast<int>(newly_free.size()) - 1; i > 0; --i) {
                int j = rng.next_int(i + 1);
                std::swap(newly_free[i], newly_free[j]);
            }
            for (int z : newly_free) {
                if (!st.in_S[z] && st.cnt[z] == 0) st.add_vertex_raw(pd, z);
            }
            if (st.S_list.size() > best_IS.size()) best_IS = st.S_list;
            misses = 0;
        } else {
            if (rng.next() & 1ULL) {
                // Keep plateau swap
            } else {
                st.remove_vertex_raw(pd, v);
                st.add_vertex_raw(pd, w);
            }
            misses++;
        }
    }
    return best_IS;
}

static std::vector<int> make_initial_cloud(const ProblemData& pd, const std::vector<int>& seed_verts, XorShift64& rng) {
    if (static_cast<int>(seed_verts.size()) == pd.M) return seed_verts;
    std::vector<int> cloud = seed_verts;
    std::vector<uint8_t> used(pd.N, 0);
    std::vector<uint16_t> c(pd.N, 0);
    for (int u : cloud) {
        used[u] = 1;
        const int32_t* row = &pd.adj[static_cast<size_t>(u) * pd.DEG];
        for (int oi = 0; oi < pd.DEG; ++oi) c[row[oi]]++;
    }
    if (static_cast<int>(cloud.size()) > pd.M) {
        // Trim extra vertices randomly
        while (static_cast<int>(cloud.size()) > pd.M) {
            int idx = rng.next_int(static_cast<int>(cloud.size()));
            cloud[idx] = cloud.back();
            cloud.pop_back();
        }
        return cloud;
    }
    // Complete to M by sampling best-of-64 low-cnt vertices
    while (static_cast<int>(cloud.size()) < pd.M) {
        int best_v = -1;
        int best_c = 1 << 20;
        for (int k = 0; k < 64; ++k) {
            int x = rng.next_int(pd.N);
            if (!used[x] && static_cast<int>(c[x]) < best_c) {
                best_c = static_cast<int>(c[x]);
                best_v = x;
            }
        }
        if (best_v < 0) {
            do { best_v = rng.next_int(pd.N); } while (used[best_v]);
        }
        used[best_v] = 1;
        cloud.push_back(best_v);
        const int32_t* row = &pd.adj[static_cast<size_t>(best_v) * pd.DEG];
        for (int oi = 0; oi < pd.DEG; ++oi) c[row[oi]]++;
    }
    return cloud;
}

static std::vector<int> load_seed_file(const ProblemData& pd, const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "ERROR: cannot open seed file: " << path << std::endl;
        std::exit(1);
    }
    std::vector<int> verts;
    std::vector<uint8_t> seen(pd.N, 0);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        std::vector<int> c(pd.d);
        bool ok = true;
        for (int j = 0; j < pd.d; ++j) {
            if (!(iss >> c[j])) { ok = false; break; }
            c[j] = ((c[j] % 7) + 7) % 7;
        }
        if (!ok) continue;
        int id = pd.encode(c);
        if (!seen[id]) {
            seen[id] = 1;
            verts.push_back(id);
        }
    }
    return verts;
}

static void save_vertices(const ProblemData& pd, const std::vector<int>& verts, const std::string& path) {
    std::ofstream out(path);
    for (int id : verts) {
        for (int j = 0; j < pd.d; ++j) {
            out << static_cast<int>(pd.coords[id][j]) << (j + 1 == pd.d ? '\n' : ' ');
        }
    }
}

static void compute_shell_defect(const ProblemData& pd, const std::vector<int>& verts,
                                 double& q_tot, double& q_1d, double& q_2d) {
    if (verts.empty()) { q_tot = q_1d = q_2d = 0.0; return; }
    ReplicaState tmp;
    tmp.init_from_vertices(pd, verts);
    double scale = static_cast<double>(pd.M) / static_cast<double>(verts.size());
    q_tot = 0.0;
    q_1d = 0.0;
    q_2d = 0.0;
    for (int m = 0; m < pd.K; ++m) {
        double p2 = tmp.re[m] * tmp.re[m] + tmp.im[m] * tmp.im[m];
        double qm = pd.wt[m] * scale * p2;
        q_tot += qm;
        if (pd.mode_hw[m] == 1) q_1d += qm;
        else if (pd.mode_hw[m] == 2) q_2d += qm;
    }
}

int main(int argc, char** argv) {
    int d = 5;
    int M = 367;
    int max_hw = 5;
    double lam_u0 = 0.0;
    int64_t steps = 2000000;
    int replicas = 32;
    uint64_t seed_num = 12345;
    std::string seed_file;
    std::string out_json;
    std::string save_best_prefix;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&](const char* nm) {
            if (i + 1 >= argc) { std::cerr << "Missing arg for " << nm << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--d") d = std::stoi(need("--d"));
        else if (a == "--M") M = std::stoi(need("--M"));
        else if (a == "--max-hw") max_hw = std::stoi(need("--max-hw"));
        else if (a == "--lam-u") lam_u0 = std::stod(need("--lam-u"));
        else if (a == "--steps") steps = std::stoll(need("--steps"));
        else if (a == "--replicas") replicas = std::stoi(need("--replicas"));
        else if (a == "--seed") seed_num = std::stoull(need("--seed"));
        else if (a == "--seed-file") seed_file = need("--seed-file");
        else if (a == "--out-json") out_json = need("--out-json");
        else if (a == "--save-best") save_best_prefix = need("--save-best");
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    double t0 = omp_get_wtime();
    ProblemData pd = build_problem(d, M, max_hw);
    startup_selftest(pd);

    std::vector<int> base_seed;
    if (!seed_file.empty()) {
        base_seed = load_seed_file(pd, seed_file);
        std::cout << "[Seed] Loaded " << base_seed.size() << " vertices from " << seed_file << std::endl;
    }

    int n_hops = static_cast<int>(pd.hops.size());
    struct RepResult {
        int64_t min_E = 1LL << 50;
        double Q_at_minE = 1e9;
        double min_Q_seen = 1e9;
        std::vector<int> min_E_cloud;
        std::vector<int> best_IS;
        int64_t accepted = 0;
    };
    std::vector<RepResult> rres(replicas);

    omp_set_num_threads(std::min(replicas, 32));
    #pragma omp parallel for schedule(dynamic, 1)
    for (int rep = 0; rep < replicas; ++rep) {
        XorShift64 rng(seed_num + 0x9e3779b97f4a7c15ULL * static_cast<uint64_t>(rep + 1));
        std::vector<int> init_verts = make_initial_cloud(pd, base_seed, rng);
        ReplicaState st;
        st.init_from_vertices(pd, init_verts);

        // Give each replica slight temperature & lam_u diversity around baseline
        double rep_u_mult = (lam_u0 == 0.0) ? 0.0 : (0.5 + 1.0 * (static_cast<double>(rep) / std::max(1, replicas - 1)));
        double lam_U_base = lam_u0 * rep_u_mult;
        double Teff_hi = 1.0 + 0.4 * (rep % 4);
        double Teff_mid = 0.34;
        double Teff_lo = 0.05;

        RepResult& rr = rres[rep];
        rr.min_E = st.E;
        rr.Q_at_minE = st.Q;
        rr.min_Q_seen = st.Q;
        rr.min_E_cloud = st.S_list;
        if (st.E == 0) rr.best_IS = st.S_list;

        std::vector<int> nc(d);
        int64_t pA_end = (steps * 40) / 100;
        int64_t pB_end = (steps * 85) / 100;

        for (int64_t step = 0; step < steps; ++step) {
            double frac = static_cast<double>(step) / static_cast<double>(steps);
            double lam_E, lam_U, T;
            if (step < pA_end) {
                double p = frac / 0.40;
                lam_E = 0.8 + 0.7 * p;
                lam_U = lam_U_base * (1.0 - 0.15 * p);
                T = lam_E * Teff_hi * std::pow(Teff_mid / Teff_hi, p);
            } else if (step < pB_end) {
                double p = (frac - 0.40) / 0.45;
                lam_E = 1.5 + 2.5 * p;
                lam_U = lam_U_base * (0.85 * (1.0 - 0.90 * p));
                T = lam_E * Teff_mid * std::pow(Teff_lo / Teff_mid, p);
            } else {
                double p = (frac - 0.85) / 0.15;
                lam_E = 8.0;
                lam_U = 0.0;
                T = std::max(0.05, lam_E * Teff_lo * (1.0 - 0.85 * p));
            }
            bool use_U = (lam_U > 1e-12);

            // Propose u in S
            int u;
            if (st.E > 0 && !st.conf_S.empty() && rng.next_int(10) < 7) {
                u = st.conf_S[rng.next_int(static_cast<int>(st.conf_S.size()))];
            } else {
                u = st.S_list[rng.next_int(M)];
            }

            // Propose v not in S
            int v = -1;
            int mode_pick = rng.next_int(10);
            if (mode_pick < 3) {
                // Local L1 in {1,2} hop around u
                const auto& hp = pd.hops[rng.next_int(n_hops)];
                const uint8_t* cu = pd.coords[u].data();
                int id = 0;
                for (int j = 0; j < d; ++j) {
                    int c = static_cast<int>(cu[j]) + static_cast<int>(hp[j]);
                    if (c < 0) c += 7;
                    else if (c >= 7) c -= 7;
                    id = id * 7 + c;
                }
                if (!st.in_S[id]) v = id;
            } else if (mode_pick < 9) {
                // Best-of-64 minimizing cnt[x]
                int best_c = 1 << 20;
                for (int k = 0; k < 64; ++k) {
                    int cand = rng.next_int(pd.N);
                    if (!st.in_S[cand] && static_cast<int>(st.cnt[cand]) < best_c) {
                        best_c = static_cast<int>(st.cnt[cand]);
                        v = cand;
                        if (best_c == 0) break;
                    }
                }
            }
            if (v < 0 || st.in_S[v]) {
                do { v = rng.next_int(pd.N); } while (st.in_S[v]);
            }

            int dE = static_cast<int>(st.cnt[v]) - static_cast<int>(st.cnt[u]) - (pd.is_adj(u, v) ? 1 : 0);
            double dq = 0.0;
            double dH;
            if (use_U) {
                dq = st.compute_dQ(pd, u, v);
                dH = lam_E * static_cast<double>(dE) + lam_U * dq;
            } else {
                dH = lam_E * static_cast<double>(dE);
            }

            bool accept = (dH <= 0.0);
            if (!accept) {
                double expo = -dH / T;
                if (expo > -30.0 && rng.next_double() < std::exp(expo)) accept = true;
            }
            if (accept) {
                st.apply_swap(pd, u, v, use_U, dq);
                rr.accepted++;
                if (use_U && (rr.accepted % 200000) == 0) st.recompute_fourier(pd);
                if (use_U && st.Q < rr.min_Q_seen) rr.min_Q_seen = st.Q;
                if (st.E < rr.min_E || (st.E == rr.min_E && (!use_U || st.Q < rr.Q_at_minE))) {
                    rr.min_E = st.E;
                    rr.Q_at_minE = use_U ? st.Q : 0.0;
                    rr.min_E_cloud = st.S_list;
                }
                if (st.E == 0 && static_cast<int>(st.S_list.size()) > static_cast<int>(rr.best_IS.size())) {
                    rr.best_IS = st.S_list;
                }
            }
        }
        // Final polish on min_E_cloud AND final state
        ReplicaState s_min;
        s_min.init_from_vertices(pd, rr.min_E_cloud);
        auto is1 = polish_to_independent_set(pd, s_min, rng);
        auto is2 = polish_to_independent_set(pd, st, rng);
        if (is1.size() > rr.best_IS.size()) rr.best_IS = std::move(is1);
        if (is2.size() > rr.best_IS.size()) rr.best_IS = std::move(is2);
    }

    // Aggregate across replicas
    int best_rep_E = 0;
    int best_rep_IS = 0;
    double best_min_Q = 1e9;
    for (int r = 0; r < replicas; ++r) {
        if (rres[r].min_E < rres[best_rep_E].min_E ||
            (rres[r].min_E == rres[best_rep_E].min_E && rres[r].Q_at_minE < rres[best_rep_E].Q_at_minE)) {
            best_rep_E = r;
        }
        if (rres[r].best_IS.size() > rres[best_rep_IS].best_IS.size()) best_rep_IS = r;
        if (rres[r].min_Q_seen < best_min_Q) best_min_Q = rres[r].min_Q_seen;
    }

    const auto& cloud = rres[best_rep_E].min_E_cloud;
    const auto& bis = rres[best_rep_IS].best_IS;
    assert(exact_edge_count(pd, cloud) == rres[best_rep_E].min_E);
    assert(exact_edge_count(pd, bis) == 0);

    double c_qt, c_q1, c_q2;
    compute_shell_defect(pd, cloud, c_qt, c_q1, c_q2);
    double i_qt, i_q1, i_q2;
    compute_shell_defect(pd, bis, i_qt, i_q1, i_q2);

    double elapsed = omp_get_wtime() - t0;
    std::cout << std::fixed << std::setprecision(6)
              << "[DONE t=" << elapsed << "s] d=" << d << " M=" << M << " K=" << pd.K
              << " lam_u=" << lam_u0
              << " | min_E=" << rres[best_rep_E].min_E
              << " (Q_tot=" << c_qt << ", Q_1D=" << c_q1 << ", Q_2D=" << c_q2 << ")"
              << " | best_IS=" << bis.size()
              << " (Q_tot=" << i_qt << ", Q_1D=" << i_q1 << ", Q_2D=" << i_q2 << ")"
              << " | min_Q_liquid=" << best_min_Q
              << std::endl;

    if (!save_best_prefix.empty()) {
        save_vertices(pd, cloud, save_best_prefix + "_cloud.txt");
        save_vertices(pd, bis, save_best_prefix + "_is.txt");
    }
    if (!out_json.empty()) {
        std::ofstream jo(out_json);
        jo << std::fixed << std::setprecision(8)
           << "{\n"
           << "  \"d\": " << d << ",\n"
           << "  \"M\": " << M << ",\n"
           << "  \"max_hw\": " << max_hw << ",\n"
           << "  \"K\": " << pd.K << ",\n"
           << "  \"lam_u\": " << lam_u0 << ",\n"
           << "  \"steps\": " << steps << ",\n"
           << "  \"replicas\": " << replicas << ",\n"
           << "  \"elapsed_sec\": " << elapsed << ",\n"
           << "  \"min_E\": " << rres[best_rep_E].min_E << ",\n"
           << "  \"cloud_Q_tot\": " << c_qt << ",\n"
           << "  \"cloud_Q_1D\": " << c_q1 << ",\n"
           << "  \"cloud_Q_2D\": " << c_q2 << ",\n"
           << "  \"best_IS_size\": " << bis.size() << ",\n"
           << "  \"best_IS_Q_tot\": " << i_qt << ",\n"
           << "  \"best_IS_Q_1D\": " << i_q1 << ",\n"
           << "  \"best_IS_Q_2D\": " << i_q2 << ",\n"
           << "  \"min_Q_liquid\": " << best_min_Q << "\n"
           << "}\n";
    }
    return 0;
}
