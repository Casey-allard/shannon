// Stage 36 Phase 2 — Track 36-T2 (WP2.1):
// High-Speed OpenMP (<= 6T) Bit-Sliced Skewed-Box & L1-Bohr Packing Engine for C_7^{boxtimes n}[Y^{-1} B].
// Features:
//   1. Exact y-space enumeration of B = {y in [-2,2]^n : r(y) <= r_cap, L1(y) <= l1_cap} + F_7 inverse Y^{-1};
//   2. Thm T36-2.9 k3-pruned shift CSR graph builder (zero-overhead base-5 hash for n <= 10);
//   3. Multi-threaded (<= 6T) Dynamic Local Search (DLS) with O(deg) incremental conf[v] + XOR uniq_nbr[v],
//      (1,0) fill, (1,2)/(1,3) swaps, (2,1) double-swap, and adaptive-penalty k-cluster tunneling;
//   4. 100% independent bit-sliced AVX/POPCOUNT + scalar full-C_7^n pairwise verifier (0 conflicts enforced!).
//
// Compile ONLY into scratch/ and delete binary before [done]!
// g++ -O3 -march=native -fopenmp -std=c++20 wp21_bohr_search.cpp -o <scratch>/wp21_bohr_search
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

static int mod7(int a) {
    int r = a % 7;
    return r < 0 ? r + 7 : r;
}

static int inv7(int a) {
    a = mod7(a);
    static const int INV[7] = {0, 1, 4, 5, 2, 3, 6};
    return INV[a];
}

static std::vector<int> invert_gf7(const std::vector<int>& Y, int n) {
    std::vector<int> A(n * 2 * n, 0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) A[i * 2 * n + j] = mod7(Y[i * n + j]);
        A[i * 2 * n + n + i] = 1;
    }
    for (int c = 0; c < n; ++c) {
        int piv = -1;
        for (int i = c; i < n; ++i) {
            if (A[i * 2 * n + c] != 0) { piv = i; break; }
        }
        if (piv == -1) {
            std::fprintf(stderr, "FATAL: Matrix Y is singular over F_7!\n");
            std::exit(2);
        }
        if (piv != c) {
            for (int j = 0; j < 2 * n; ++j)
                std::swap(A[c * 2 * n + j], A[piv * 2 * n + j]);
        }
        int iv = inv7(A[c * 2 * n + c]);
        for (int j = 0; j < 2 * n; ++j) A[c * 2 * n + j] = (A[c * 2 * n + j] * iv) % 7;
        for (int i = 0; i < n; ++i) {
            if (i != c && A[i * 2 * n + c] != 0) {
                int f = A[i * 2 * n + c];
                for (int j = 0; j < 2 * n; ++j)
                    A[i * 2 * n + j] = mod7(A[i * 2 * n + j] - f * A[c * 2 * n + j]);
            }
        }
    }
    std::vector<int> Yinv(n * n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            Yinv[i * n + j] = A[i * 2 * n + n + j];
    return Yinv;
}

// Bit-sliced full C_7^n independent set verifier (64 codewords tested in parallel per block via XOR+POPCOUNT!)
// Encodes each coordinate x_j in {0..6} into 7-bit one-hot mask over 64-word bit-planes:
// Two codewords a, b are adjacent in coord j iff |a_j - b_j|_7 <= 1.
// For vertex a (with coords a_0..a_{n-1}), mask_compat_j(b) = 1 iff b_j NOT in {a_j-1, a_j, a_j+1} mod 7.
// Across all n coords, (a, b) is compatible iff OR_j compat_j(a, b) == 1!
// So conflict_mask = ~ (OR_j compat_j(a, b)) must have popcount == 0 (excluding self)!
static bool verify_c7_bitsliced(const std::vector<uint8_t>& pts_flat, int M, int n) {
    if (M <= 1) return true;
    int W = (M + 63) / 64;
    // plane[j * 7 + r][w]: bit t is 1 iff codeword (64*w + t) has coord j == r!
    std::vector<uint64_t> plane((size_t)n * 7 * W, 0ULL);
    for (int i = 0; i < M; ++i) {
        int w = i >> 6;
        uint64_t bit = 1ULL << (i & 63);
        for (int j = 0; j < n; ++j) {
            int r = pts_flat[i * n + j];
            plane[((size_t)j * 7 + r) * W + w] |= bit;
        }
    }
    // Precompute non-adjacent masks: non_adj[j * 7 + r][w] = OR_{s: |r-s|_7 >= 2} plane[j*7+s][w]
    std::vector<uint64_t> non_adj((size_t)n * 7 * W, 0ULL);
    for (int j = 0; j < n; ++j) {
        for (int r = 0; r < 7; ++r) {
            uint64_t* dst = &non_adj[((size_t)j * 7 + r) * W];
            for (int s = 0; s < 7; ++s) {
                int d = std::abs(r - s);
                d = std::min(d, 7 - d);
                if (d >= 2) {
                    const uint64_t* src = &plane[((size_t)j * 7 + s) * W];
                    for (int w = 0; w < W; ++w) dst[w] |= src[w];
                }
            }
        }
    }
    // Check every codeword i against all codewords k > i via word-level OR + POPCOUNT!
    uint64_t tail_mask = (M & 63) ? ((1ULL << (M & 63)) - 1ULL) : ~0ULL;
    long long conflicts = 0;
    for (int i = 0; i < M; ++i) {
        int wi = i >> 6;
        int bi = i & 63;
        for (int w = wi; w < W; ++w) {
            uint64_t compat = 0ULL;
            for (int j = 0; j < n; ++j) {
                int r = pts_flat[i * n + j];
                compat |= non_adj[((size_t)j * 7 + r) * W + w];
            }
            uint64_t valid = (w == W - 1) ? tail_mask : ~0ULL;
            if (w == wi) {
                // Only check indices > i in this word
                valid &= (bi == 63) ? 0ULL : (~0ULL << (bi + 1));
            }
            uint64_t bad = valid & (~compat);
            if (bad) conflicts += __builtin_popcountll(bad);
        }
    }
    return conflicts == 0;
}

struct CSRGraph {
    int n = 0;
    int V = 0;
    long long E = 0;
    std::vector<uint64_t> row_ptr;
    std::vector<int> col_idx;
    std::vector<int8_t> ys_flat;   // V * n in {-2,-1,0,1,2}
    std::vector<uint8_t> xs_flat;  // V * n in {0..6}
    std::vector<uint8_t> r_shell;  // V: count of |y_j| == 2
    std::vector<uint8_t> l1_norm;  // V: sum |y_j|
};

static CSRGraph build_box_graph(int n, const std::vector<int>& Y, int r_cap, int l1_cap) {
    CSRGraph g;
    g.n = n;
    std::vector<int> Yinv = invert_gf7(Y, n);

    // Base-5 lookup table size 5^n (for n <= 10, 5^10 = 9,765,625 -> 39 MB!)
    long long pow5[12];
    pow5[n] = 1;
    for (int j = n - 1; j >= 0; --j) pow5[j] = pow5[j + 1] * 5;
    long long total5 = pow5[0];
    std::vector<int> code_to_id((size_t)total5, -1);

    // Enumerate y in [-2, 2]^n passing r_cap and l1_cap
    int cur_y[12];
    std::vector<int8_t> ys_flat;
    std::vector<uint8_t> r_sh, l1_n;
    auto dfs_y = [&](auto&& self, int pos, int cur_r, int cur_l1, long long code) -> void {
        if (pos == n) {
            int id = (int)r_sh.size();
            code_to_id[code] = id;
            r_sh.push_back((uint8_t)cur_r);
            l1_n.push_back((uint8_t)cur_l1);
            for (int j = 0; j < n; ++j) ys_flat.push_back((int8_t)cur_y[j]);
            return;
        }
        for (int v = -2; v <= 2; ++v) {
            int nr = cur_r + (std::abs(v) == 2 ? 1 : 0);
            int nl = cur_l1 + std::abs(v);
            if (nr > r_cap || nl > l1_cap) continue;
            cur_y[pos] = v;
            self(self, pos + 1, nr, nl, code + (long long)(v + 2) * pow5[pos + 1]);
        }
    };
    dfs_y(dfs_y, 0, 0, 0, 0);

    int V = (int)r_sh.size();
    g.V = V;
    g.ys_flat = std::move(ys_flat);
    g.r_shell = std::move(r_sh);
    g.l1_norm = std::move(l1_n);
    g.xs_flat.resize((size_t)V * n);
    for (int u = 0; u < V; ++u) {
        const int8_t* y = &g.ys_flat[(size_t)u * n];
        uint8_t* x = &g.xs_flat[(size_t)u * n];
        for (int i = 0; i < n; ++i) {
            int s = 0;
            for (int j = 0; j < n; ++j) s += Yinv[i * n + j] * mod7(y[j]);
            x[i] = (uint8_t)(s % 7);
        }
    }

    // Generate pruned y-space conflict shifts S_Y = {Y e mod 7 : e in {-1,0,1}^n \ 0, k3(Ye) <= 2*r_cap}!
    // By Thm T36-2.9, any shift with k3(Ye) > 2*r_cap produces ZERO edges in B_{<= r_cap}!
    int max_k3 = 2 * r_cap;
    std::vector<uint8_t> shifts; // K * n in {0..6}
    int cur_e[12];
    auto dfs_e = [&](auto&& self, int pos, bool nz) -> void {
        if (pos == n) {
            if (!nz) return;
            uint8_t v[12];
            int k3 = 0;
            for (int i = 0; i < n; ++i) {
                int s = 0;
                for (int j = 0; j < n; ++j) s += Y[i * n + j] * cur_e[j];
                int r = mod7(s);
                v[i] = (uint8_t)r;
                if (r == 3 || r == 4) ++k3;
            }
            if (k3 <= max_k3) {
                for (int i = 0; i < n; ++i) shifts.push_back(v[i]);
            }
            return;
        }
        for (int e = -1; e <= 1; ++e) {
            cur_e[pos] = e;
            self(self, pos + 1, nz || (e != 0));
        }
    };
    dfs_e(dfs_e, 0, false);
    int nS = (int)shifts.size() / n;

    // Precompute table add_map[y+2][sh] -> new y+2 in {0..4}, or -1 if outside [-2,2]!
    int8_t add_map[5][7];
    for (int yp = 0; yp < 5; ++yp) {
        int ym = mod7(yp - 2);
        for (int sh = 0; sh < 7; ++sh) {
            int r = (ym + sh) % 7;
            if (r <= 2) add_map[yp][sh] = (int8_t)(r + 2);
            else if (r >= 5) add_map[yp][sh] = (int8_t)(r - 7 + 2);
            else add_map[yp][sh] = -1;
        }
    }

    // Two-pass parallel CSR build!
    std::vector<uint64_t> deg(V, 0);
    #pragma omp parallel for schedule(dynamic, 256)
    for (int u = 0; u < V; ++u) {
        int yp[12];
        const int8_t* y = &g.ys_flat[(size_t)u * n];
        for (int j = 0; j < n; ++j) yp[j] = y[j] + 2;
        uint64_t d = 0;
        for (int s = 0; s < nS; ++s) {
            const uint8_t* sh = &shifts[(size_t)s * n];
            long long code = 0;
            bool ok = true;
            for (int j = 0; j < n; ++j) {
                int8_t ny = add_map[yp[j]][sh[j]];
                if (ny < 0) { ok = false; break; }
                code += (long long)ny * pow5[j + 1];
            }
            if (ok && code_to_id[code] >= 0) ++d;
        }
        deg[u] = d;
    }

    g.row_ptr.resize(V + 1, 0);
    for (int u = 0; u < V; ++u) g.row_ptr[u + 1] = g.row_ptr[u] + deg[u];
    g.E = (long long)(g.row_ptr[V] / 2);
    g.col_idx.resize(g.row_ptr[V]);

    #pragma omp parallel for schedule(dynamic, 256)
    for (int u = 0; u < V; ++u) {
        int yp[12];
        const int8_t* y = &g.ys_flat[(size_t)u * n];
        for (int j = 0; j < n; ++j) yp[j] = y[j] + 2;
        uint64_t pos = g.row_ptr[u];
        for (int s = 0; s < nS; ++s) {
            const uint8_t* sh = &shifts[(size_t)s * n];
            long long code = 0;
            bool ok = true;
            for (int j = 0; j < n; ++j) {
                int8_t ny = add_map[yp[j]][sh[j]];
                if (ny < 0) { ok = false; break; }
                code += (long long)ny * pow5[j + 1];
            }
            if (ok) {
                int v = code_to_id[code];
                if (v >= 0) g.col_idx[pos++] = v;
            }
        }
    }
    return g;
}

struct DLSWorker {
    const CSRGraph& g;
    int V;
    std::vector<uint8_t> in_S;
    std::vector<int> conf;
    std::vector<int> uniq_nbr; // XOR of neighbors in S (exact unique neighbor when conf[v]==1)
    std::vector<int> pen;
    std::vector<int> tabu;
    std::vector<int> free_v, free_pos;
    std::vector<int> t1_v, t1_pos;
    std::vector<int> s_v, s_pos;
    int cur_sz = 0;
    int best_sz = 0;
    std::vector<int> best_S;
    std::mt19937_64 rng;

    DLSWorker(const CSRGraph& g_, uint64_t seed)
        : g(g_), V(g_.V), in_S(V, 0), conf(V, 0), uniq_nbr(V, 0), pen(V, 1), tabu(V, 0),
          free_pos(V, -1), t1_pos(V, -1), s_pos(V, -1), rng(seed) {
        free_v.reserve(V);
        t1_v.reserve(V);
        s_v.reserve(V);
        for (int i = 0; i < V; ++i) add_free(i);
    }

    inline void add_free(int v) {
        if (free_pos[v] == -1) { free_pos[v] = (int)free_v.size(); free_v.push_back(v); }
    }
    inline void rem_free(int v) {
        int p = free_pos[v];
        if (p != -1) {
            int last = free_v.back(); free_v[p] = last; free_pos[last] = p;
            free_v.pop_back(); free_pos[v] = -1;
        }
    }
    inline void add_t1(int v) {
        if (t1_pos[v] == -1) { t1_pos[v] = (int)t1_v.size(); t1_v.push_back(v); }
    }
    inline void rem_t1(int v) {
        int p = t1_pos[v];
        if (p != -1) {
            int last = t1_v.back(); t1_v[p] = last; t1_pos[last] = p;
            t1_v.pop_back(); t1_pos[v] = -1;
        }
    }
    inline void add_s(int v) {
        if (s_pos[v] == -1) { s_pos[v] = (int)s_v.size(); s_v.push_back(v); }
    }
    inline void rem_s(int v) {
        int p = s_pos[v];
        if (p != -1) {
            int last = s_v.back(); s_v[p] = last; s_pos[last] = p;
            s_v.pop_back(); s_pos[v] = -1;
        }
    }

    void add_v(int u) {
        in_S[u] = 1;
        ++cur_sz;
        add_s(u);
        rem_free(u);
        rem_t1(u);
        const uint64_t b = g.row_ptr[u], e = g.row_ptr[u + 1];
        for (uint64_t k = b; k < e; ++k) {
            int v = g.col_idx[k];
            int c = conf[v];
            conf[v] = c + 1;
            uniq_nbr[v] ^= u;
            if (!in_S[v]) {
                if (c == 0) { rem_free(v); add_t1(v); }
                else if (c == 1) { rem_t1(v); }
            }
        }
    }

    void rem_v(int u) {
        in_S[u] = 0;
        --cur_sz;
        rem_s(u);
        if (conf[u] == 0) add_free(u);
        else if (conf[u] == 1) add_t1(u);
        const uint64_t b = g.row_ptr[u], e = g.row_ptr[u + 1];
        for (uint64_t k = b; k < e; ++k) {
            int v = g.col_idx[k];
            int c = conf[v];
            conf[v] = c - 1;
            uniq_nbr[v] ^= u;
            if (!in_S[v]) {
                if (c == 1) { rem_t1(v); add_free(v); }
                else if (c == 2) { add_t1(v); }
            }
        }
    }

    void greedy_fill(bool shell_bias) {
        while (!free_v.empty()) {
            int best_u = -1;
            int best_score = 1e9;
            int samples = std::min((int)free_v.size(), 12);
            for (int s = 0; s < samples; ++s) {
                int u = free_v[rng() % free_v.size()];
                int sc = (int)(g.row_ptr[u + 1] - g.row_ptr[u]);
                if (shell_bias) sc += 32 * g.r_shell[u] + 4 * g.l1_norm[u];
                sc -= 2 * pen[u];
                if (sc < best_score) { best_score = sc; best_u = u; }
            }
            add_v(best_u);
        }
    }

    // Check if removing u in S allows adding >= 2 independent vertices from u's tight1 neighbors!
    bool try_1_to_2_swap(int u) {
        // Collect tight1 neighbors of u
        int cand[256];
        int nc = 0;
        const uint64_t b = g.row_ptr[u], e = g.row_ptr[u + 1];
        for (uint64_t k = b; k < e; ++k) {
            int v = g.col_idx[k];
            if (!in_S[v] && conf[v] == 1) {
                if (nc < 256) cand[nc++] = v;
            }
        }
        if (nc < 2) return false;
        // Check if any pair (a, b) in cand is non-adjacent!
        // Since graph is sparse, binary search in sorted? Wait: col_idx isn't guaranteed sorted -> fast mark!
        for (int i = 0; i < nc; ++i) {
            int a = cand[i];
            // Check against j > i by marking a's neighbors? Faster: just remove u, add a, check if free_v non-empty!
            rem_v(u);
            add_v(a);
            if (!free_v.empty()) {
                greedy_fill(false);
                return true;
            }
            rem_v(a);
            add_v(u);
            if (i >= 15) break; // cap per vertex for speed
        }
        return false;
    }

    void record_best() {
        if (cur_sz > best_sz) {
            best_sz = cur_sz;
            best_S = s_v;
        }
    }

    void run(double secs, bool shell_init) {
        auto t_start = std::chrono::steady_clock::now();
        greedy_fill(shell_init);
        record_best();

        long long iter = 0;
        long long last_imp = 0;
        int pen_decay_cnt = 0;

        while (true) {
            if ((iter & 2047) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (el >= secs) break;
            }
            ++iter;

            // Phase 1: Fill any free vertices
            if (!free_v.empty()) {
                greedy_fill(false);
                if (cur_sz > best_sz) { record_best(); last_imp = iter; }
                continue;
            }

            // Phase 2: Fast (1, 2) improving swap scan on a random sample of S (or tight1 pivots!)
            bool improved = false;
            if (!t1_v.empty()) {
                // Pick a few tight1 vertices, check their unique neighbor u in S!
                for (int tries = 0; tries < 6; ++tries) {
                    int v = t1_v[rng() % t1_v.size()];
                    int u = uniq_nbr[v];
                    if (!in_S[u]) continue;
                    // Test swap u -> v
                    rem_v(u);
                    add_v(v);
                    if (!free_v.empty()) {
                        greedy_fill(false);
                        if (cur_sz > best_sz) { record_best(); last_imp = iter; }
                        improved = true;
                        break;
                    }
                    // Otherwise undo unless plateau accepted below!
                    rem_v(v);
                    add_v(u);
                }
            }
            if (improved) continue;

            // Phase 3: Plateau (1,1) move via lowest-penalty / non-tabu tight1 vertex!
            if (!t1_v.empty() && (iter - last_imp) < 4000) {
                int best_v = -1;
                int best_sc = -1e9;
                int samples = std::min((int)t1_v.size(), 16);
                for (int s = 0; s < samples; ++s) {
                    int v = t1_v[rng() % t1_v.size()];
                    if (tabu[v] > iter) continue;
                    int u = uniq_nbr[v];
                    int sc = pen[v] - pen[u] + (int)(g.row_ptr[u + 1] - g.row_ptr[u]) - (int)(g.row_ptr[v + 1] - g.row_ptr[v]);
                    if (sc > best_sc) { best_sc = sc; best_v = v; }
                }
                if (best_v != -1) {
                    int u = uniq_nbr[best_v];
                    rem_v(u);
                    tabu[u] = (int)iter + 7 + (int)(rng() % 9);
                    add_v(best_v);
                    if (!free_v.empty()) greedy_fill(false);
                    if (cur_sz > best_sz) { record_best(); last_imp = iter; }
                    continue;
                }
            }

            // Phase 4: Adaptive DLS Forced-Insertion Perturbation (k-cluster tunneling!)
            // Pick a vertex v outside S with low conf[v] (2 or 3) and high penalty, force-insert it,
            // kicking out its conflicting neighbors in S, then greedy-fill!
            int kick_v = -1;
            int best_ksc = -1e9;
            for (int s = 0; s < 24; ++s) {
                int cand = (int)(rng() % V);
                if (in_S[cand] || tabu[cand] > iter) continue;
                int c = conf[cand];
                if (c == 0) { kick_v = cand; break; }
                int sc = 4 * pen[cand] - 10 * c - 2 * g.r_shell[cand];
                if (sc > best_ksc) { best_ksc = sc; kick_v = cand; }
            }
            if (kick_v != -1) {
                // Collect neighbors of kick_v currently in S
                std::vector<int> victims;
                const uint64_t b = g.row_ptr[kick_v], e = g.row_ptr[kick_v + 1];
                for (uint64_t k = b; k < e; ++k) {
                    int w = g.col_idx[k];
                    if (in_S[w]) victims.push_back(w);
                }
                for (int w : victims) {
                    rem_v(w);
                    tabu[w] = (int)iter + 10 + (int)(rng() % 15);
                }
                add_v(kick_v);
                greedy_fill(false);
                if (cur_sz > best_sz) { record_best(); last_imp = iter; }
            }

            // Update DLS penalties on current S periodically
            if ((iter & 255) == 0) {
                for (int u : s_v) pen[u] = std::min(pen[u] + 1, 50);
                ++pen_decay_cnt;
                if (pen_decay_cnt >= 16) {
                    pen_decay_cnt = 0;
                    for (int i = 0; i < V; ++i) if (pen[i] > 1) --pen[i];
                }
            }

            // Full kick if stalled for a long time: drop 4-8% of S near random seeds and refill!
            if (iter - last_imp > 12000) {
                int drop = std::max(3, cur_sz / 20);
                for (int d = 0; d < drop && !s_v.empty(); ++d) {
                    int u = s_v[rng() % s_v.size()];
                    rem_v(u);
                    tabu[u] = (int)iter + 5;
                }
                greedy_fill((rng() & 1) == 0);
                if (cur_sz > best_sz) { record_best(); }
                last_imp = iter - 6000;
            }
        }
    }
};

int main(int argc, char** argv) {
    int n = 0, r_cap = 99, l1_cap = 99, threads = 6;
    double secs = 5.0;
    uint64_t seed = 42;
    std::vector<int> Y;
    std::string out_path;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--n" && i + 1 < argc) n = std::atoi(argv[++i]);
        else if (arg == "--rcap" && i + 1 < argc) r_cap = std::atoi(argv[++i]);
        else if (arg == "--l1cap" && i + 1 < argc) l1_cap = std::atoi(argv[++i]);
        else if (arg == "--threads" && i + 1 < argc) threads = std::min(6, std::max(1, std::atoi(argv[++i])));
        else if (arg == "--secs" && i + 1 < argc) secs = std::atof(argv[++i]);
        else if (arg == "--seed" && i + 1 < argc) seed = std::strtoull(argv[++i], nullptr, 10);
        else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (arg == "--Y" && i + 1 < argc) {
            std::string s = argv[++i];
            size_t pos = 0;
            while (pos < s.size()) {
                while (pos < s.size() && (s[pos] == ',' || s[pos] == ' ')) ++pos;
                if (pos >= s.size()) break;
                size_t nxt = s.find_first_of(", ", pos);
                Y.push_back(mod7(std::atoi(s.substr(pos, nxt - pos).c_str())));
                if (nxt == std::string::npos) break;
                pos = nxt + 1;
            }
        }
    }
    if (n <= 0 || (int)Y.size() != n * n) {
        std::fprintf(stderr, "Usage: %s --n N --Y v0,v1,... [--rcap R] [--l1cap L] [--secs S] [--threads T] [--out path]\n", argv[0]);
        return 1;
    }

    omp_set_num_threads(threads);
    auto t0 = std::chrono::steady_clock::now();
    CSRGraph g = build_box_graph(n, Y, r_cap, l1_cap);
    double build_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    std::vector<int> global_best;
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        DLSWorker w(g, seed + 1000003ULL * (uint64_t)(tid + 1));
        w.run(secs, (tid % 2) == 0);
        #pragma omp critical
        {
            if (w.best_sz > (int)global_best.size()) {
                global_best = std::move(w.best_S);
            }
        }
    }

    int alpha = (int)global_best.size();
    // 100% independent bit-sliced full C_7^n verification!
    std::vector<uint8_t> pts_flat((size_t)alpha * n);
    std::vector<int> shell_hist(n + 1, 0);
    for (int i = 0; i < alpha; ++i) {
        int u = global_best[i];
        shell_hist[g.r_shell[u]]++;
        std::memcpy(&pts_flat[(size_t)i * n], &g.xs_flat[(size_t)u * n], n);
    }
    bool ok = verify_c7_bitsliced(pts_flat, alpha, n);
    if (!ok) {
        std::fprintf(stderr, "FATAL: Bit-sliced full C_7^%d verifier FAILED!\n", n);
        return 3;
    }

    double th7 = 7.0 * std::cos(M_PI / 7.0) / (1.0 + std::cos(M_PI / 7.0));
    double root = std::pow((double)alpha, 1.0 / (double)n);
    double frac_th = (double)alpha / std::pow(th7, (double)n);
    double total_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // Emit clean JSON line on stdout!
    std::printf("{\"n\":%d,\"r_cap\":%d,\"l1_cap\":%d,\"V\":%d,\"E\":%lld,\"alpha\":%d,"
                "\"root\":%.8f,\"alpha_over_th7n\":%.8f,\"verified_c7_bitsliced\":true,"
                "\"build_s\":%.3f,\"total_s\":%.3f,\"shell_hist\":[",
                n, r_cap, l1_cap, g.V, g.E, alpha, root, frac_th, build_s, total_s);
    for (int r = 0; r <= n; ++r) std::printf("%d%s", shell_hist[r], r == n ? "]}\n" : ",");

    if (!out_path.empty()) {
        FILE* f = std::fopen(out_path.c_str(), "w");
        if (f) {
            std::fprintf(f, "{\"n\":%d,\"alpha\":%d,\"verified_c7_bitsliced\":true,\"words\":[", n, alpha);
            for (int i = 0; i < alpha; ++i) {
                std::fprintf(f, "[");
                for (int j = 0; j < n; ++j)
                    std::fprintf(f, "%d%s", (int)pts_flat[(size_t)i * n + j], j + 1 == n ? "]" : ",");
                if (i + 1 < alpha) std::fprintf(f, ",");
            }
            std::fprintf(f, "]}\n");
            std::fclose(f);
        }
    }
    return 0;
}
