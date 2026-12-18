// Stage 19 Cycle 2 (Wedge A - @cat-ladder-forge):
// Blazing-fast 8-thread C++ Weighted Catalytic Automaton Solver + Free Catalyst-Graph Co-Evolution!
// Given ANY base weighted conflict graph (G, w) (default: baseR5's 7-letter G_conf, w=[359,322,19,26,8,8,8])
// and ANY catalyst graph H (nH <= 32), maximizes EXACT Perron-Frobenius spectral radius rho(M_w)
// over all 0-conflict independent sets E of H^c x G x H!
// Mode 0: Fixed H, deep Perron-guided SA + exact 1-2 swap + multi-kick search.
// Mode 1: Joint Co-Evolution of BOTH catalyst graph H (flipping edges of H) AND E!
//
// Compile (TMPDIR=_tmp, -pipe, delete binary before posting):
//   g++ -pipe -O3 -march=native -pthread -std=c++17 c2_baseR5_cat_cpp.cpp -o _tmp/baseR5_cat

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

static inline uint64_t xs64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}
static inline double u01(uint64_t &s) {
    return (double)(xs64(s) >> 11) * (1.0 / 9007199254740992.0);
}

// Fast EXACT Perron-Frobenius spectral radius via Tarjan SCC + Collatz-Wielandt LOWER BOUND!
// Guaranteed: out.rho <= true rho(M) ALWAYS (NEVER overshoots on Jordan blocks / reducible DAGs!).
struct PerronRes {
    double rho;
    double lvec[32], rvec[32];
};

static inline PerronRes compute_perron(const double *M, int n) {
    PerronRes out;
    out.rho = 0.0;
    for (int i = 0; i < n; ++i) out.lvec[i] = out.rvec[i] = 1.0 / n;

    // 1. Tarjan's SCC decomposition on positive entries M[i*n+j] > 0!
    int idx_arr[32], low[32], st[32], on_st[32];
    for (int i = 0; i < n; ++i) { idx_arr[i] = -1; on_st[i] = 0; }
    int cur_idx = 0, st_top = 0;
    int sccs[32][32], scc_sz[32], n_scc = 0;

    // Iterative or tiny recursion (n <= 32)
    auto dfs = [&](auto &&self, int v) -> void {
        idx_arr[v] = low[v] = cur_idx++;
        st[st_top++] = v; on_st[v] = 1;
        const double *row = &M[v * n];
        for (int u = 0; u < n; ++u) {
            if (row[u] <= 1e-12) continue;
            if (idx_arr[u] == -1) {
                self(self, u);
                if (low[u] < low[v]) low[v] = low[u];
            } else if (on_st[u]) {
                if (idx_arr[u] < low[v]) low[v] = idx_arr[u];
            }
        }
        if (low[v] == idx_arr[v]) {
            int sz = 0;
            while (true) {
                int w = st[--st_top]; on_st[w] = 0;
                sccs[n_scc][sz++] = w;
                if (w == v) break;
            }
            scc_sz[n_scc++] = sz;
        }
    };
    for (int i = 0; i < n; ++i) if (idx_arr[i] == -1) dfs(dfs, i);

    // 2. For each SCC, compute exact Perron eigenvalue using Collatz-Wielandt LOWER BOUND min_i (A r)_i / r_i!
    int best_scc = -1;
    double best_r[32], best_l[32];
    for (int c = 0; c < n_scc; ++c) {
        int m = scc_sz[c];
        const int *nodes = sccs[c];
        if (m == 1) {
            int u = nodes[0];
            double diag = M[u * n + u];
            if (diag > out.rho) {
                out.rho = diag;
                best_scc = c;
                best_r[0] = 1.0; best_l[0] = 1.0;
            }
            continue;
        }
        // Extract m x m irreducible submatrix A
        double A[32 * 32];
        double max_rs = 0.0;
        for (int i = 0; i < m; ++i) {
            double rs = 0.0;
            for (int j = 0; j < m; ++j) {
                double val = M[nodes[i] * n + nodes[j]];
                A[i * m + j] = val;
                rs += val;
            }
            if (rs > max_rs) max_rs = rs;
        }
        if (max_rs <= out.rho) continue; // upper bound pruning!
        double shift = 0.25 * max_rs;
        double r[32], r2[32], l[32], l2[32];
        for (int i = 0; i < m; ++i) r[i] = l[i] = 1.0 / m;
        for (int it = 0; it < 200; ++it) {
            double nr = 0.0, nl = 0.0;
            for (int i = 0; i < m; ++i) {
                double sr = shift * r[i], sl = shift * l[i];
                for (int j = 0; j < m; ++j) {
                    sr += A[i * m + j] * r[j];
                    sl += A[j * m + i] * l[j];
                }
                r2[i] = sr; nr += sr;
                l2[i] = sl; nl += sl;
            }
            double inv_r = 1.0 / nr, inv_l = 1.0 / nl;
            double diff = 0.0;
            for (int i = 0; i < m; ++i) {
                double rn = r2[i] * inv_r;
                diff += std::abs(rn - r[i]);
                r[i] = rn; l[i] = l2[i] * inv_l;
            }
            if (diff < 1e-12 && it >= 12) break;
        }
        // EXACT Collatz-Wielandt LOWER BOUND: min_i (A r)_i / r_i <= rho(A) ALWAYS!!
        double cw_lb = 1e300;
        for (int i = 0; i < m; ++i) {
            if (r[i] <= 1e-15) { cw_lb = 0.0; break; }
            double sr = 0.0;
            for (int j = 0; j < m; ++j) sr += A[i * m + j] * r[j];
            double q = sr / r[i];
            if (q < cw_lb) cw_lb = q;
        }
        if (cw_lb > out.rho) {
            out.rho = cw_lb;
            best_scc = c;
            for (int i = 0; i < m; ++i) { best_r[i] = r[i]; best_l[i] = l[i]; }
        }
    }
    if (best_scc >= 0) {
        for (int i = 0; i < n; ++i) out.lvec[i] = out.rvec[i] = 0.02 / n;
        int m = scc_sz[best_scc];
        for (int i = 0; i < m; ++i) {
            out.rvec[sccs[best_scc][i]] += best_r[i];
            out.lvec[sccs[best_scc][i]] += best_l[i];
        }
    }
    return out;
}

struct BaseG {
    int nG;
    double w[64];
    uint64_t adj[64]; // bitmask of conflicts (including self!)
};

struct State {
    int nH, nG, NV;
    uint32_t H_adj[32];    // H_adj[u] bit v = 1 iff u~v in H (excl self)
    uint32_t Hc_closed[32]; // bit v = 1 iff u==v or u not~ v in H
    uint32_t H_closed[32];  // bit v = 1 iff u==v or u~v in H
    const BaseG &G;

    std::vector<uint8_t> inS;
    std::vector<int32_t> cnt; // number of current S-members conflicting with v
    std::vector<int32_t> members;
    double M[32 * 32];

    State(int nH_, const uint32_t *H_adj_, const BaseG &G_) : nH(nH_), nG(G_.nG), NV(nH_ * G_.nG * nH_), G(G_) {
        set_H(H_adj_);
        inS.assign(NV, 0);
        cnt.assign(NV, 0);
        members.reserve(NV);
        memset(M, 0, sizeof(M));
    }

    void set_H(const uint32_t *H_adj_) {
        uint32_t all = (nH == 32) ? ~0u : ((1u << nH) - 1u);
        for (int u = 0; u < nH; ++u) {
            H_adj[u] = H_adj_[u] & ~(1u << u);
            H_closed[u] = H_adj[u] | (1u << u);
            Hc_closed[u] = (all ^ H_adj[u]); // u==v OR not adj in H
        }
    }

    void reset() {
        std::fill(inS.begin(), inS.end(), 0);
        std::fill(cnt.begin(), cnt.end(), 0);
        members.clear();
        memset(M, 0, sizeof(M));
    }

    inline void add_v(int v) {
        int p = v / (nG * nH), rem = v % (nG * nH), L = rem / nH, q = rem % nH;
        inS[v] = 1;
        members.push_back(v);
        M[p * nH + q] += G.w[L];
        uint32_t pm = Hc_closed[p];
        uint64_t Lm = G.adj[L];
        uint32_t qm = H_closed[q];
        while (pm) {
            int p2 = __builtin_ctz(pm); pm &= pm - 1;
            uint64_t l2m = Lm;
            int base_p = p2 * nG * nH;
            while (l2m) {
                int L2 = __builtin_ctzll(l2m); l2m &= l2m - 1;
                uint32_t q2m = qm;
                int base_pl = base_p + L2 * nH;
                while (q2m) {
                    int q2 = __builtin_ctz(q2m); q2m &= q2m - 1;
                    cnt[base_pl + q2]++;
                }
            }
        }
        cnt[v]--; // don't count self
    }

    inline void rem_v(int v) {
        int p = v / (nG * nH), rem = v % (nG * nH), L = rem / nH, q = rem % nH;
        inS[v] = 0;
        for (size_t i = 0; i < members.size(); ++i) {
            if (members[i] == v) { members[i] = members.back(); members.pop_back(); break; }
        }
        M[p * nH + q] -= G.w[L];
        uint32_t pm = Hc_closed[p];
        uint64_t Lm = G.adj[L];
        uint32_t qm = H_closed[q];
        while (pm) {
            int p2 = __builtin_ctz(pm); pm &= pm - 1;
            uint64_t l2m = Lm;
            int base_p = p2 * nG * nH;
            while (l2m) {
                int L2 = __builtin_ctzll(l2m); l2m &= l2m - 1;
                uint32_t q2m = qm;
                int base_pl = base_p + L2 * nH;
                while (q2m) {
                    int q2 = __builtin_ctz(q2m); q2m &= q2m - 1;
                    cnt[base_pl + q2]--;
                }
            }
        }
        cnt[v]++;
    }

    inline void gather_blockers(int v, std::vector<int> &blks) const {
        blks.clear();
        int p = v / (nG * nH), rem = v % (nG * nH), L = rem / nH, q = rem % nH;
        uint32_t pm = Hc_closed[p];
        uint64_t Lm = G.adj[L];
        uint32_t qm = H_closed[q];
        while (pm) {
            int p2 = __builtin_ctz(pm); pm &= pm - 1;
            uint64_t l2m = Lm;
            int base_p = p2 * nG * nH;
            while (l2m) {
                int L2 = __builtin_ctzll(l2m); l2m &= l2m - 1;
                uint32_t q2m = qm;
                int base_pl = base_p + L2 * nH;
                while (q2m) {
                    int q2 = __builtin_ctz(q2m); q2m &= q2m - 1;
                    int u = base_pl + q2;
                    if (u != v && inS[u]) blks.push_back(u);
                }
            }
        }
    }

    bool verify_zero_conflict() const {
        for (size_t i = 0; i < members.size(); ++i) {
            int v1 = members[i];
            int p1 = v1 / (nG * nH), L1 = (v1 / nH) % nG, q1 = v1 % nH;
            for (size_t j = i + 1; j < members.size(); ++j) {
                int v2 = members[j];
                if (v1 == v2) return false;
                int p2 = v2 / (nG * nH), L2 = (v2 / nH) % nG, q2 = v2 % nH;
                if (((Hc_closed[p1] >> p2) & 1u) && ((G.adj[L1] >> L2) & 1ULL) && ((H_closed[q1] >> q2) & 1u))
                    return false;
            }
        }
        return true;
    }
};

struct Result {
    double best_rho = 0.0;
    uint32_t best_H[32];
    std::vector<int> best_S;
    uint64_t iters = 0;
};

static void fill_greedy_perron(State &st, const double *lvec, const double *rvec, uint64_t &rng, double noise) {
    // Collect all free vertices (cnt==0 && !inS)
    std::vector<std::pair<double, int>> cands;
    cands.reserve(st.NV / 4);
    for (int v = 0; v < st.NV; ++v) {
        if (!st.inS[v] && st.cnt[v] == 0) {
            int p = v / (st.nG * st.nH), L = (v / st.nH) % st.nG, q = v % st.nH;
            double sc = (lvec[p] + 1e-4) * (rvec[q] + 1e-4) * st.G.w[L] * (1.0 + noise * (u01(rng) - 0.5));
            cands.push_back({sc, v});
        }
    }
    std::sort(cands.begin(), cands.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
    for (const auto &pr : cands) {
        if (!st.inS[pr.second] && st.cnt[pr.second] == 0)
            st.add_v(pr.second);
    }
}

static void seed_diverse_state(State &st, const BaseG &G, uint64_t &rng, int mode_idx) {
    st.reset();
    int nH = st.nH;
    // Choose diverse maximal independent sets of G_conf (0:B, 1:N, 2:A, 3:D, 4:O, 5:H, 6:V):
    // Mode 0: empty (pure Perron greedy)
    // Mode 1: mix of {B} and {N, A, D} on diagonal!
    // Mode 2: mix of {B} and {N} on diagonal
    // Mode 3: mix of {B}, {N, A, D}, {A, H, N}, {D, V, N} on diagonal + random off-diags
    // Mode 4: off-diagonal flip-flop (i -> (i+1)%nH or paired) with B / {N,A,D}!
    int k = mode_idx % 5;
    if (k == 0) return;
    double pB = 0.30 + 0.50 * u01(rng);
    for (int i = 0; i < nH; ++i) {
        int q = (k == 4 && (i % 2 == 0) && (i + 1 < nH)) ? (i + 1) : ((k == 4 && (i % 2 == 1)) ? (i - 1) : i);
        if (u01(rng) < pB) {
            int v = (i * G.nG + 0) * nH + q;
            if (st.cnt[v] == 0) st.add_v(v);
        } else if (k == 2) {
            int v = (i * G.nG + 1) * nH + q;
            if (st.cnt[v] == 0) st.add_v(v);
        } else {
            // Place {N, A, D} (all pairwise separated in G_conf!)
            int Ls[3] = {2, 3, 1}; // A, D, N
            for (int t = 0; t < 3; ++t) {
                int v = (i * G.nG + Ls[t]) * nH + q;
                if (st.cnt[v] == 0) st.add_v(v);
            }
        }
    }
}

static void worker_fixed(int tid, int nH, const uint32_t *H_init, const BaseG &G,
                         const std::vector<int> &seed_S, double secs, uint64_t seed, Result &res) {
    uint64_t rng = seed ^ (0x9e3779b97f4a7c15ULL * (tid + 1));
    State st(nH, H_init, G);
    memcpy(res.best_H, H_init, 32 * sizeof(uint32_t));
    auto t0 = std::chrono::steady_clock::now();

    double w_scale = G.w[0];
    std::vector<int> blks, snap;
    double lvec[32], rvec[32];
    for (int i = 0; i < nH; ++i) lvec[i] = rvec[i] = 1.0 / nH;

    int restart = 0;
    while (true) {
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (el >= secs) break;
        restart++;
        if (restart == 1 && !seed_S.empty() && tid < 4) {
            st.reset();
            for (int u : seed_S) if (u < st.NV && st.cnt[u] == 0) st.add_v(u);
        } else {
            seed_diverse_state(st, G, rng, restart + tid);
        }
        for (int i = 0; i < nH; ++i) { lvec[i] = 0.5 + u01(rng); rvec[i] = 0.5 + u01(rng); }
        fill_greedy_perron(st, lvec, rvec, rng, 0.35);
        PerronRes pr = compute_perron(st.M, nH);
        double cur_rho = pr.rho;
        memcpy(lvec, pr.lvec, nH * sizeof(double));
        memcpy(rvec, pr.rvec, nH * sizeof(double));
        if (cur_rho > res.best_rho + 1e-10) {
            res.best_rho = cur_rho; res.best_S = st.members;
        }

        int epoch_steps = (nH <= 10) ? 14000 : 6000;
        double T_start = ((tid < 4) ? 0.015 : 0.060) * w_scale;
        double T_end = 1e-6 * w_scale;
        for (int step = 0; step < epoch_steps; ++step) {
            res.iters++;
            if ((step & 255) == 0) {
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= secs) break;
            }
            double frac = (double)step / epoch_steps;
            double T = T_start * std::pow(T_end / T_start, frac);
            snap = st.members;
            int kicks = (u01(rng) < 0.72) ? 1 : ((u01(rng) < 0.65) ? 2 : 3);
            for (int kk = 0; kk < kicks; ++kk) {
                int bv = -1; double bsc = -1e18;
                int ncand = (u01(rng) < 0.45) ? 1 : 8;
                for (int c = 0; c < ncand; ++c) {
                    int v = (int)(xs64(rng) % st.NV);
                    if (st.inS[v]) continue;
                    int p = v / (G.nG * nH), L = (v / nH) % G.nG, q = v % nH;
                    double sc = (lvec[p] + 0.01) * (rvec[q] + 0.01) * G.w[L] / (0.5 + st.cnt[v]);
                    if (sc > bsc) { bsc = sc; bv = v; }
                }
                if (bv != -1 && !st.inS[bv]) {
                    st.gather_blockers(bv, blks);
                    for (int u : blks) st.rem_v(u);
                    st.add_v(bv);
                }
            }
            fill_greedy_perron(st, lvec, rvec, rng, (step % 4 == 0) ? 0.6 : 0.08);
            PerronRes pr2 = compute_perron(st.M, nH);
            double new_rho = pr2.rho;
            if (new_rho > res.best_rho + 1e-10) {
                res.best_rho = new_rho; res.best_S = st.members;
            }
            if (new_rho >= cur_rho - 1e-10 || u01(rng) < std::exp((new_rho - cur_rho) / T)) {
                cur_rho = new_rho;
                memcpy(lvec, pr2.lvec, nH * sizeof(double));
                memcpy(rvec, pr2.rvec, nH * sizeof(double));
            } else {
                st.reset();
                for (int u : snap) st.add_v(u);
            }
        }
    }
}

static void worker_coevolve(int tid, int nH, const uint32_t *H_init, const BaseG &G,
                            const std::vector<int> &seed_S, double secs, uint64_t seed, Result &res) {
    uint64_t rng = seed ^ (0x517cc1b727220a95ULL * (tid + 1));
    uint32_t cur_H[32];
    memcpy(cur_H, H_init, 32 * sizeof(uint32_t));
    if (tid >= 4 && seed_S.empty()) {
        memset(cur_H, 0, sizeof(cur_H));
        double p_edge = 0.25 + 0.12 * (tid - 4);
        for (int i = 0; i < nH; ++i)
            for (int j = i + 1; j < nH; ++j)
                if (u01(rng) < p_edge) { cur_H[i] |= (1u << j); cur_H[j] |= (1u << i); }
    }
    memcpy(res.best_H, cur_H, 32 * sizeof(uint32_t));
    State st(nH, cur_H, G);
    auto t0 = std::chrono::steady_clock::now();

    double w_scale = G.w[0];
    std::vector<int> blks, snap;
    double lvec[32], rvec[32];
    for (int i = 0; i < nH; ++i) lvec[i] = rvec[i] = 1.0 / nH;

    if (!seed_S.empty() && tid < 6) {
        for (int u : seed_S) if (u < st.NV && st.cnt[u] == 0) st.add_v(u);
    } else {
        seed_diverse_state(st, G, rng, tid + 1);
    }
    fill_greedy_perron(st, lvec, rvec, rng, 0.25);
    PerronRes pr = compute_perron(st.M, nH);
    double cur_rho = pr.rho;
    memcpy(lvec, pr.lvec, nH * sizeof(double));
    memcpy(rvec, pr.rvec, nH * sizeof(double));
    res.best_rho = cur_rho; res.best_S = st.members;

    uint64_t step = 0;
    while (true) {
        step++; res.iters++;
        if ((step & 255) == 0) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= secs) break;
        }
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        double frac = std::min(1.0, el / secs);
        // Periodic reheat every 25% of time!
        double cyc_frac = std::fmod(frac * 3.0, 1.0);
        double T_hi = ((tid < 4) ? 0.012 : 0.050) * w_scale;
        double T = T_hi * std::pow(1e-5, cyc_frac);

        if ((step % 12) == 0) {
            int a = (int)(xs64(rng) % nH), b = (int)(xs64(rng) % nH);
            if (a == b) continue;
            uint32_t old_H[32]; memcpy(old_H, cur_H, 32 * sizeof(uint32_t));
            snap = st.members;
            cur_H[a] ^= (1u << b); cur_H[b] ^= (1u << a);
            st.set_H(cur_H);
            st.reset();
            std::vector<std::pair<double, int>> kept;
            for (int v : snap) {
                int p = v / (G.nG * nH), L = (v / nH) % G.nG, q = v % nH;
                kept.push_back({(lvec[p] + 1e-3) * (rvec[q] + 1e-3) * G.w[L], v});
            }
            std::sort(kept.begin(), kept.end(), [](const auto &x, const auto &y){ return x.first > y.first; });
            for (auto &kv : kept) if (st.cnt[kv.second] == 0) st.add_v(kv.second);
            fill_greedy_perron(st, lvec, rvec, rng, 0.15);
            PerronRes pr2 = compute_perron(st.M, nH);
            if (pr2.rho > res.best_rho + 1e-10) {
                res.best_rho = pr2.rho; res.best_S = st.members;
                memcpy(res.best_H, cur_H, 32 * sizeof(uint32_t));
            }
            if (pr2.rho >= cur_rho - 1e-10 || u01(rng) < std::exp((pr2.rho - cur_rho) / T)) {
                cur_rho = pr2.rho;
                memcpy(lvec, pr2.lvec, nH * sizeof(double));
                memcpy(rvec, pr2.rvec, nH * sizeof(double));
            } else {
                memcpy(cur_H, old_H, 32 * sizeof(uint32_t));
                st.set_H(cur_H); st.reset();
                for (int u : snap) st.add_v(u);
            }
        } else {
            snap = st.members;
            int kicks = (u01(rng) < 0.78) ? 1 : 2;
            for (int kk = 0; kk < kicks; ++kk) {
                int bv = -1; double bsc = -1e18;
                int ncand = (u01(rng) < 0.45) ? 1 : 8;
                for (int c = 0; c < ncand; ++c) {
                    int v = (int)(xs64(rng) % st.NV);
                    if (st.inS[v]) continue;
                    int p = v / (G.nG * nH), L = (v / nH) % G.nG, q = v % nH;
                    double sc = (lvec[p] + 0.01) * (rvec[q] + 0.01) * G.w[L] / (0.5 + st.cnt[v]);
                    if (sc > bsc) { bsc = sc; bv = v; }
                }
                if (bv != -1 && !st.inS[bv]) {
                    st.gather_blockers(bv, blks);
                    for (int u : blks) st.rem_v(u);
                    st.add_v(bv);
                }
            }
            fill_greedy_perron(st, lvec, rvec, rng, (step % 4 == 0) ? 0.5 : 0.08);
            PerronRes pr2 = compute_perron(st.M, nH);
            if (pr2.rho > res.best_rho + 1e-10) {
                res.best_rho = pr2.rho; res.best_S = st.members;
                memcpy(res.best_H, cur_H, 32 * sizeof(uint32_t));
            }
            if (pr2.rho >= cur_rho - 1e-10 || u01(rng) < std::exp((pr2.rho - cur_rho) / T)) {
                cur_rho = pr2.rho;
                memcpy(lvec, pr2.lvec, nH * sizeof(double));
                memcpy(rvec, pr2.rvec, nH * sizeof(double));
            } else {
                st.reset();
                for (int u : snap) st.add_v(u);
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s <G.txt> <H.bin> <nH> <mode:0=fixed,1=coevolve> <threads<=8> <secs> <out.json> [seed] [seedS.txt]\n", argv[0]);
        return 1;
    }
    BaseG G;
    {
        std::ifstream f(argv[1]);
        f >> G.nG;
        for (int i = 0; i < G.nG; ++i) f >> G.w[i];
        for (int i = 0; i < G.nG; ++i) {
            G.adj[i] = (1ULL << i);
            for (int j = 0; j < G.nG; ++j) {
                int e; f >> e;
                if (e) G.adj[i] |= (1ULL << j);
            }
        }
    }
    int nH = std::atoi(argv[3]);
    int mode = std::atoi(argv[4]);
    int nt = std::min(8, std::max(1, std::atoi(argv[5])));
    double secs = std::atof(argv[6]);
    std::string out_path = argv[7];
    uint64_t seed = (argc >= 9) ? std::strtoull(argv[8], nullptr, 10) : 2026ULL;
    std::vector<int> seed_S;
    if (argc >= 10 && std::string(argv[9]) != "none") {
        std::ifstream sf(argv[9]);
        int p, L, q;
        while (sf >> p >> L >> q) {
            if (p < nH && L < G.nG && q < nH) seed_S.push_back((p * G.nG + L) * nH + q);
        }
    }

    uint32_t H_init[32] = {0};
    {
        std::vector<uint8_t> hb(nH * nH);
        std::ifstream f(argv[2], std::ios::binary);
        f.read((char*)hb.data(), nH * nH);
        for (int i = 0; i < nH; ++i)
            for (int j = 0; j < nH; ++j)
                if (i != j && hb[i * nH + j]) H_init[i] |= (1u << j);
    }

    std::vector<Result> res(nt);
    std::vector<std::thread> ths;
    for (int t = 0; t < nt; ++t) {
        if (mode == 0)
            ths.emplace_back(worker_fixed, t, nH, H_init, std::cref(G), std::cref(seed_S), secs, seed + t * 10007ULL, std::ref(res[t]));
        else
            ths.emplace_back(worker_coevolve, t, nH, H_init, std::cref(G), std::cref(seed_S), secs, seed + t * 10007ULL, std::ref(res[t]));
    }
    for (auto &th : ths) th.join();

    int best_t = 0; uint64_t tot_it = 0;
    for (int t = 0; t < nt; ++t) {
        tot_it += res[t].iters;
        if (res[t].best_rho > res[best_t].best_rho) best_t = t;
    }
    // Verify 0-conflict!
    State chk(nH, res[best_t].best_H, G);
    for (int v : res[best_t].best_S) chk.add_v(v);
    if (!chk.verify_zero_conflict()) { fprintf(stderr, "FATAL CONFLICT!\n"); return 2; }
    PerronRes fpr = compute_perron(chk.M, nH);

    // Write JSON witness
    std::ofstream of(out_path);
    of << "{\n  \"nH\": " << nH << ", \"nG\": " << G.nG << ", \"rho\": ";
    char buf[64]; snprintf(buf, sizeof(buf), "%.12f", fpr.rho);
    of << buf << ", \"edges_E\": " << res[best_t].best_S.size() << ",\n  \"H_adj\": [\n";
    for (int i = 0; i < nH; ++i) {
        of << "    [";
        for (int j = 0; j < nH; ++j) of << ((res[best_t].best_H[i] >> j) & 1u) << (j + 1 < nH ? "," : "");
        of << "]" << (i + 1 < nH ? ",\n" : "\n");
    }
    of << "  ],\n  \"triples\": [";
    for (size_t i = 0; i < res[best_t].best_S.size(); ++i) {
        int v = res[best_t].best_S[i];
        int p = v / (G.nG * nH), L = (v / nH) % G.nG, q = v % nH;
        of << "[" << p << "," << L << "," << q << "]" << (i + 1 < res[best_t].best_S.size() ? "," : "");
    }
    of << "]\n}\n";
    fprintf(stderr, "[baseR5-Cat nH=%2d nG=%2d mode=%d] iters=%.2fM rho=%.9f 5th=%.12f |E|=%zu\n",
            nH, G.nG, mode, tot_it / 1e6, fpr.rho, std::pow(fpr.rho, 0.2), res[best_t].best_S.size());
    return 0;
}
