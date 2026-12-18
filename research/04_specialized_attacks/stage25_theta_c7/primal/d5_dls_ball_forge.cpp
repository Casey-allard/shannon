// d5_dls_ball_forge.cpp
// Full-torus C_7^5 (16,807 vertices) unconstrained + chiral-biased MIS discovery forge.
// Combines:
//   1. O(1) XOR-Blocker incremental state (free_list, tight1_list, blocker_xor)
//   2. Exhaustive (1,2)-augmentation scan over tight1 buckets
//   3. Dynamic Local Search (Pullan-Hoos breakout penalties) plateau (1,1)-walks
//   4. Exact 128-bit Tomita MCQ branch-and-bound (k, k+1) & tunneling (k, k) Ball-Ruin-and-Recreate
//   5. Zero-conflict half-torus memetic crossover across 12 OpenMP workers
//   6. Non-baseR5 orbit invariant filter (saves diverse pool of |S| >= 360 sets + best chiral sets)
//
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 d5_dls_ball_forge.cpp -o ../scratch/d5_dls_ball_forge
// Run: CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=12 ../scratch/d5_dls_ball_forge <seconds> <out_json>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <mutex>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static constexpr int D = 5;
static constexpr int N = 16807; // 7^5
static constexpr int DEG_CLOSED = 243; // 3^5

static uint8_t COORD[N][D];
static uint16_t NBR[N][DEG_CLOSED];
static uint16_t NEG_V[N];
static uint8_t CLOSE7[7][7];
static uint8_t DIST7[7][7];

static void init_graph() {
    for (int a = 0; a < 7; ++a) {
        for (int b = 0; b < 7; ++b) {
            int df = std::abs(a - b);
            int d7 = std::min(df, 7 - df);
            DIST7[a][b] = static_cast<uint8_t>(d7);
            CLOSE7[a][b] = (d7 <= 1) ? 1 : 0;
        }
    }
    int pow7[5] = {2401, 343, 49, 7, 1};
    for (int v = 0; v < N; ++v) {
        int x = v;
        int nv = 0;
        for (int c = 0; c < D; ++c) {
            COORD[v][c] = static_cast<uint8_t>(x / pow7[c]);
            x %= pow7[c];
            int nc = (7 - COORD[v][c]) % 7;
            nv += nc * pow7[c];
        }
        NEG_V[v] = static_cast<uint16_t>(nv);
    }
    int offs[243][5];
    int idx = 0;
    for (int d0 = -1; d0 <= 1; ++d0)
        for (int d1 = -1; d1 <= 1; ++d1)
            for (int d2 = -1; d2 <= 1; ++d2)
                for (int d3 = -1; d3 <= 1; ++d3)
                    for (int d4 = -1; d4 <= 1; ++d4) {
                        offs[idx][0] = (d0 + 7) % 7;
                        offs[idx][1] = (d1 + 7) % 7;
                        offs[idx][2] = (d2 + 7) % 7;
                        offs[idx][3] = (d3 + 7) % 7;
                        offs[idx][4] = (d4 + 7) % 7;
                        ++idx;
                    }
    for (int v = 0; v < N; ++v) {
        for (int k = 0; k < DEG_CLOSED; ++k) {
            int u = 0;
            for (int c = 0; c < D; ++c) {
                int nc = COORD[v][c] + offs[k][c];
                if (nc >= 7) nc -= 7;
                u += nc * pow7[c];
            }
            NBR[v][k] = static_cast<uint16_t>(u);
        }
    }
}

static inline bool is_close(int u, int v) {
    return CLOSE7[COORD[u][0]][COORD[v][0]] &
           CLOSE7[COORD[u][1]][COORD[v][1]] &
           CLOSE7[COORD[u][2]][COORD[v][2]] &
           CLOSE7[COORD[u][3]][COORD[v][3]] &
           CLOSE7[COORD[u][4]][COORD[v][4]];
}

static inline int linf_dist(int u, int v) {
    int m = DIST7[COORD[u][0]][COORD[v][0]];
    for (int c = 1; c < D; ++c) {
        int d = DIST7[COORD[u][c]][COORD[v][c]];
        if (d > m) m = d;
    }
    return m;
}

static inline int l1_dist(int u, int v) {
    return DIST7[COORD[u][0]][COORD[v][0]] +
           DIST7[COORD[u][1]][COORD[v][1]] +
           DIST7[COORD[u][2]][COORD[v][2]] +
           DIST7[COORD[u][3]][COORD[v][3]] +
           DIST7[COORD[u][4]][COORD[v][4]];
}

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        return s = x;
    }
    inline uint32_t next_u32(uint32_t bound) {
        return static_cast<uint32_t>(next() % bound);
    }
};

// 128-bit bitset for exact localized Ball-Ruin-and-Recreate MIS (Tomita MCQ)
struct Bits128 {
    uint64_t lo, hi;
    inline bool empty() const { return (lo | hi) == 0; }
    inline int popcnt() const { return __builtin_popcountll(lo) + __builtin_popcountll(hi); }
    inline void set(int i) {
        if (i < 64) lo |= (1ULL << i);
        else hi |= (1ULL << (i - 64));
    }
    inline void clear(int i) {
        if (i < 64) lo &= ~(1ULL << i);
        else hi &= ~(1ULL << (i - 64));
    }
    inline bool test(int i) const {
        return (i < 64) ? ((lo >> i) & 1ULL) : ((hi >> (i - 64)) & 1ULL);
    }
    inline int first_bit() const {
        if (lo) return __builtin_ctzll(lo);
        return 64 + __builtin_ctzll(hi);
    }
    inline Bits128 operator&(const Bits128& o) const { return {lo & o.lo, hi & o.hi}; }
    inline Bits128 andnot(const Bits128& o) const { return {lo & ~o.lo, hi & ~o.hi}; }
};

struct ExactBallMIS {
    int n;
    Bits128 non_adj[128]; // bit j is 1 iff i and j are NON-adjacent (compatible in MIS)
    Bits128 adj[128];     // bit j is 1 iff i and j CONFLICT (edge in C_7^5)
    int best_sz;
    int target_min;
    int nodes;
    int node_limit;
    uint32_t best_pen_score;
    uint32_t v_pen[128];
    int best_verts[128];
    int cur_verts[128];

    void solve(const std::vector<uint16_t>& F, const uint32_t* global_pen,
               const uint8_t* was_removed, int k_old, int max_nodes, bool want_tunnel) {
        n = static_cast<int>(F.size());
        if (n > 128) n = 128;
        for (int i = 0; i < n; ++i) {
            non_adj[i] = {0, 0};
            adj[i] = {0, 0};
            // Slight bias against previously removed vertices when tunneling at equal size
            v_pen[i] = global_pen[F[i]] * 4 + (was_removed[F[i]] ? 3 : 0);
        }
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                if (is_close(F[i], F[j])) {
                    adj[i].set(j);
                    adj[j].set(i);
                } else {
                    non_adj[i].set(j);
                    non_adj[j].set(i);
                }
            }
        }
        best_sz = want_tunnel ? (k_old - 1) : k_old;
        target_min = k_old;
        best_pen_score = 0xFFFFFFFFU;
        nodes = 0;
        node_limit = max_nodes;

        Bits128 P = {0, 0};
        for (int i = 0; i < n; ++i) P.set(i);
        dfs(P, 0, 0);
    }

    // Greedy sequential clique cover (= coloring of complement = upper bound on MIS)
    void dfs(Bits128 P, int depth, uint32_t cur_pen) {
        if (++nodes > node_limit) return;
        if (P.empty()) {
            if (depth > best_sz || (depth == best_sz && cur_pen < best_pen_score)) {
                best_sz = depth;
                best_pen_score = cur_pen;
                std::memcpy(best_verts, cur_verts, depth * sizeof(int));
            }
            return;
        }
        // Quick popcount bound
        int pcnt = P.popcnt();
        if (depth + pcnt < best_sz) return;
        if (depth + pcnt == best_sz && cur_pen >= best_pen_score) return;

        // Partition P into cliques (each clique contributes at most 1 to MIS)
        int order[128];
        int col[128];
        int m = 0;
        int cnum = 0;
        Bits128 U = P;
        while (!U.empty()) {
            ++cnum;
            Bits128 Q = U;
            while (!Q.empty()) {
                int v = Q.first_bit();
                U.clear(v);
                Q.clear(v);
                // Keep vertices in Q that are ADJACENT (conflicting) with v to grow a clique!
                Q = Q & adj[v];
                order[m] = v;
                col[m] = cnum;
                ++m;
            }
        }
        for (int i = m - 1; i >= 0; --i) {
            if (depth + col[i] < best_sz) return;
            if (depth + col[i] == best_sz && best_sz > target_min) return; // already found strict improvement!
            int v = order[i];
            P.clear(v);
            cur_verts[depth] = v;
            dfs(P & non_adj[v], depth + 1, cur_pen + v_pen[v]);
            if (nodes > node_limit) return;
        }
    }
};

struct WorkerState {
    uint8_t in_S[N];
    uint8_t blocked[N];
    uint16_t blocker_xor[N];
    uint32_t pen[N];

    // O(1) maintained lists
    std::vector<uint16_t> S_list;
    int S_pos[N];

    std::vector<uint16_t> free_list;
    int free_pos[N];

    std::vector<uint16_t> tight1_list;
    int tight1_pos[N];

    // Bucket arrays for (1,2)-augmentation scan
    int head_b[N];
    int next_b[N];
    uint16_t b_cnt[N];

    // Temp array for ball ruin
    uint8_t was_removed[N];

    XorShift64 rng;
    ExactBallMIS ball_solver;
    bool chiral_bias;
    int chiral_weight;

    explicit WorkerState(uint64_t seed, bool chiral, int cw)
        : rng(seed), chiral_bias(chiral), chiral_weight(cw) {
        S_list.reserve(512);
        free_list.reserve(N);
        tight1_list.reserve(4096);
        std::memset(was_removed, 0, sizeof(was_removed));
        reset_empty();
    }

    inline void free_add(uint16_t v) {
        free_pos[v] = static_cast<int>(free_list.size());
        free_list.push_back(v);
    }
    inline void free_rem(uint16_t v) {
        int p = free_pos[v];
        uint16_t last = free_list.back();
        free_list[p] = last;
        free_pos[last] = p;
        free_list.pop_back();
        free_pos[v] = -1;
    }
    inline void tight1_add(uint16_t v) {
        tight1_pos[v] = static_cast<int>(tight1_list.size());
        tight1_list.push_back(v);
    }
    inline void tight1_rem(uint16_t v) {
        int p = tight1_pos[v];
        uint16_t last = tight1_list.back();
        tight1_list[p] = last;
        tight1_pos[last] = p;
        tight1_list.pop_back();
        tight1_pos[v] = -1;
    }

    void reset_empty() {
        std::memset(in_S, 0, sizeof(in_S));
        std::memset(blocked, 0, sizeof(blocked));
        std::memset(blocker_xor, 0, sizeof(blocker_xor));
        std::memset(pen, 0, sizeof(pen));
        S_list.clear();
        tight1_list.clear();
        free_list.resize(N);
        for (int v = 0; v < N; ++v) {
            S_pos[v] = -1;
            tight1_pos[v] = -1;
            free_list[v] = static_cast<uint16_t>(v);
            free_pos[v] = v;
        }
    }

    void add_v(uint16_t u) {
        in_S[u] = 1;
        S_pos[u] = static_cast<int>(S_list.size());
        S_list.push_back(u);
        const uint16_t* nb = NBR[u];
        for (int k = 0; k < DEG_CLOSED; ++k) {
            uint16_t w = nb[k];
            uint8_t b = blocked[w];
            if (b == 0) {
                free_rem(w);
            } else if (b == 1) {
                // Since S was independent before adding u, no other x in S is in N[u]
                tight1_rem(w);
            }
            blocked[w] = static_cast<uint8_t>(b + 1);
            blocker_xor[w] ^= u;
            if (b == 0 && w != u) {
                tight1_add(w);
            }
        }
    }

    void rem_v(uint16_t u) {
        in_S[u] = 0;
        int p = S_pos[u];
        uint16_t last = S_list.back();
        S_list[p] = last;
        S_pos[last] = p;
        S_list.pop_back();
        S_pos[u] = -1;

        const uint16_t* nb = NBR[u];
        for (int k = 0; k < DEG_CLOSED; ++k) {
            uint16_t w = nb[k];
            uint8_t b = blocked[w];
            if (b == 1 && w != u) {
                tight1_rem(w);
            }
            uint8_t nb_val = static_cast<uint8_t>(b - 1);
            blocked[w] = nb_val;
            blocker_xor[w] ^= u;
            if (nb_val == 0) {
                free_add(w);
            } else if (nb_val == 1) {
                tight1_add(w);
            }
        }
    }

    void greedy_fill() {
        while (!free_list.empty()) {
            // Tournament over up to 16 free vertices minimizing penalty (+ chiral penalty if active)
            int sz = static_cast<int>(free_list.size());
            int trials = std::min(sz, 16);
            uint16_t best_v = free_list[rng.next_u32(sz)];
            uint32_t best_sc = score_v(best_v);
            for (int t = 1; t < trials; ++t) {
                uint16_t v = free_list[rng.next_u32(sz)];
                uint32_t sc = score_v(v);
                if (sc < best_sc) {
                    best_sc = sc;
                    best_v = v;
                }
            }
            add_v(best_v);
        }
    }

    inline uint32_t score_v(uint16_t v) const {
        uint32_t sc = pen[v];
        if (chiral_bias && in_S[NEG_V[v]]) sc += chiral_weight;
        return sc;
    }

    // Exhaustive O(|tight1|) check for ANY (1,2)-augmentation!
    bool try_12_augment() {
        int ts = static_cast<int>(tight1_list.size());
        if (ts < 2) return false;
        // Clear buckets only for vertices in S
        for (uint16_t u : S_list) {
            head_b[u] = -1;
            b_cnt[u] = 0;
        }
        for (int i = 0; i < ts; ++i) {
            uint16_t v = tight1_list[i];
            uint16_t u = blocker_xor[v];
            next_b[v] = head_b[u];
            head_b[u] = v;
            b_cnt[u]++;
        }
        // Check each u in S with b_cnt[u] >= 2 (random start index to diversify)
        int ns = static_cast<int>(S_list.size());
        int off = static_cast<int>(rng.next_u32(ns));
        for (int ii = 0; ii < ns; ++ii) {
            uint16_t u = S_list[(off + ii) % ns];
            if (b_cnt[u] < 2) continue;
            // Collect up to 64 tight1 neighbors of u
            uint16_t cand[64];
            int m = 0;
            for (int cur = head_b[u]; cur != -1 && m < 64; cur = next_b[cur]) {
                cand[m++] = static_cast<uint16_t>(cur);
            }
            for (int a = 0; a < m; ++a) {
                for (int b = a + 1; b < m; ++b) {
                    if (!is_close(cand[a], cand[b])) {
                        uint16_t v1 = cand[a], v2 = cand[b];
                        rem_v(u);
                        add_v(v1);
                        add_v(v2);
                        greedy_fill();
                        return true;
                    }
                }
            }
        }
        return false;
    }

    // Plateau (1,1)-swap choosing low-penalty tight1 vertex
    bool plateau_step(int tourney_k) {
        int ts = static_cast<int>(tight1_list.size());
        if (ts == 0) return false;
        uint16_t best_v = tight1_list[rng.next_u32(ts)];
        uint32_t best_sc = score_v(best_v);
        for (int t = 1; t < tourney_k; ++t) {
            uint16_t v = tight1_list[rng.next_u32(ts)];
            uint32_t sc = score_v(v);
            if (sc < best_sc) {
                best_sc = sc;
                best_v = v;
            }
        }
        uint16_t u = blocker_xor[best_v];
        rem_v(u);
        add_v(best_v);
        if (!free_list.empty()) {
            greedy_fill();
            return true; // strict improvement!
        }
        return false;
    }

    // Exact Localized Ball-Ruin-and-Recreate: remove k closest vertices in S around a center,
    // solve induced MIS on free_list exactly via 128-bit Tomita MCQ!
    // Returns +1 if strict size gain, 0 if tunneled at same size, -1 if no change.
    int exact_ball_ruin(int k_target, int max_nodes, bool allow_tunnel) {
        if (static_cast<int>(S_list.size()) <= k_target) return -1;
        // Pick center vertex: half the time highest-penalty in a small sample of S, half random in V
        uint16_t center;
        if (rng.next() & 1) {
            center = S_list[rng.next_u32(S_list.size())];
            uint32_t best_p = pen[center];
            for (int t = 0; t < 6; ++t) {
                uint16_t c2 = S_list[rng.next_u32(S_list.size())];
                if (pen[c2] > best_p) { best_p = pen[c2]; center = c2; }
            }
        } else {
            center = static_cast<uint16_t>(rng.next_u32(N));
        }

        // Rank S_list by (l1_dist + noise) to center
        int ns = static_cast<int>(S_list.size());
        std::vector<std::pair<int, uint16_t>> dists(ns);
        for (int i = 0; i < ns; ++i) {
            uint16_t u = S_list[i];
            int d = l1_dist(center, u) * 4 + linf_dist(center, u) * 2 + static_cast<int>(rng.next_u32(3));
            dists[i] = {d, u};
        }
        std::nth_element(dists.begin(), dists.begin() + k_target, dists.end());
        std::sort(dists.begin(), dists.begin() + k_target);

        std::vector<uint16_t> removed;
        removed.reserve(k_target);
        for (int i = 0; i < k_target; ++i) {
            uint16_t u = dists[i].second;
            rem_v(u);
            removed.push_back(u);
            was_removed[u] = 1;
            if (free_list.size() > 110 && removed.size() >= 4) {
                break; // keep exact solver super fast
            }
        }
        int k_actual = static_cast<int>(removed.size());
        if (free_list.size() > 128) {
            // Roll back last vertex if still > 128
            while (free_list.size() > 128 && removed.size() > 2) {
                uint16_t u = removed.back();
                removed.pop_back();
                was_removed[u] = 0;
                add_v(u);
            }
            k_actual = static_cast<int>(removed.size());
        }

        std::vector<uint16_t> F = free_list;
        int ret = -1;
        if (F.size() <= 128 && F.size() > static_cast<size_t>(k_actual)) {
            ball_solver.solve(F, pen, was_removed, k_actual, max_nodes, allow_tunnel);
            if (ball_solver.best_sz > k_actual) {
                for (int i = 0; i < ball_solver.best_sz; ++i) {
                    add_v(F[ball_solver.best_verts[i]]);
                }
                greedy_fill();
                ret = 1;
            } else if (allow_tunnel && ball_solver.best_sz == k_actual) {
                // Check if different from removed
                int diff = 0;
                for (int i = 0; i < k_actual; ++i) {
                    if (!was_removed[F[ball_solver.best_verts[i]]]) ++diff;
                }
                if (diff > 0) {
                    for (int i = 0; i < k_actual; ++i) {
                        add_v(F[ball_solver.best_verts[i]]);
                    }
                    greedy_fill();
                    ret = 0;
                } else {
                    for (uint16_t u : removed) add_v(u);
                }
            } else {
                for (uint16_t u : removed) add_v(u);
            }
        } else {
            for (uint16_t u : removed) add_v(u);
        }

        for (uint16_t u : removed) was_removed[u] = 0;
        return ret;
    }

    // Load a set (verifying independence), plus greedy refill
    void load_set(const std::vector<uint16_t>& verts) {
        reset_empty();
        for (uint16_t v : verts) {
            if (blocked[v] == 0) add_v(v);
        }
        greedy_fill();
    }

    // Zero-conflict half-torus crossover between A and randomly-transformed B
    void crossover_from(const std::vector<uint16_t>& A, const std::vector<uint16_t>& B) {
        // Apply random translation + coord permutation + signs to B
        int perm[5] = {0, 1, 2, 3, 4};
        for (int i = 4; i > 0; --i) std::swap(perm[i], perm[rng.next_u32(i + 1)]);
        int sign[5], shift[5];
        for (int c = 0; c < 5; ++c) {
            sign[c] = (rng.next() & 1) ? 1 : 6; // +1 or -1 mod 7
            shift[c] = static_cast<int>(rng.next_u32(7));
        }
        int pow7[5] = {2401, 343, 49, 7, 1};
        int cut_coord = static_cast<int>(rng.next_u32(5));
        int cut_off = static_cast<int>(rng.next_u32(7));

        reset_empty();
        // Take {0,1,2} + cut_off from A
        for (uint16_t u : A) {
            int r = (COORD[u][cut_coord] - cut_off + 7) % 7;
            if (r <= 2 && blocked[u] == 0) add_v(u);
        }
        // Take {4,5} + cut_off from transformed B (guaranteed distance >= 2 from {0,1,2}!)
        for (uint16_t u : B) {
            int nc[5];
            for (int c = 0; c < 5; ++c) {
                nc[c] = (sign[c] * COORD[u][perm[c]] + shift[c]) % 7;
            }
            int v = nc[0]*pow7[0] + nc[1]*pow7[1] + nc[2]*pow7[2] + nc[3]*pow7[3] + nc[4]*pow7[4];
            int r = (nc[cut_coord] - cut_off + 7) % 7;
            if ((r == 4 || r == 5) && blocked[v] == 0) add_v(static_cast<uint16_t>(v));
        }
        greedy_fill();
    }

    // Perturbation: kick out k random vertices, add random non-adjacent ones with low penalty
    void perturb(int k) {
        if (static_cast<int>(S_list.size()) <= k) return;
        for (int i = 0; i < k; ++i) {
            uint16_t u = S_list[rng.next_u32(S_list.size())];
            rem_v(u);
        }
        // Add random free vertices (preferring ones that were NOT just removed, i.e., low pen)
        greedy_fill();
    }

    void bump_penalties() {
        uint32_t maxp = 0;
        for (uint16_t u : S_list) {
            pen[u] += 1;
            if (pen[u] > maxp) maxp = pen[u];
        }
        if (maxp > 200) {
            for (int v = 0; v < N; ++v) pen[v] >>= 1;
        }
    }
};

struct SavedWitness {
    int size;
    int raw_inv;
    int min_1d_slice;
    uint64_t slice_hash;
    std::string mode;
    std::vector<uint16_t> verts;
};

static bool verify_independent(const std::vector<uint16_t>& verts) {
    for (size_t i = 0; i < verts.size(); ++i) {
        if (verts[i] >= N) return false;
        for (size_t j = i + 1; j < verts.size(); ++j) {
            if (verts[i] == verts[j] || is_close(verts[i], verts[j])) return false;
        }
    }
    return true;
}

static SavedWitness make_witness(const std::vector<uint16_t>& verts, const std::string& mode) {
    SavedWitness w;
    w.size = static_cast<int>(verts.size());
    w.mode = mode;
    w.verts = verts;
    std::sort(w.verts.begin(), w.verts.end());

    std::vector<uint8_t> mark(N, 0);
    for (uint16_t v : w.verts) mark[v] = 1;
    int rinv = 0;
    for (uint16_t v : w.verts) if (mark[NEG_V[v]]) ++rinv;
    w.raw_inv = rinv;

    int min_sl = 999999;
    std::array<std::array<int, 7>, 5> sl{};
    for (uint16_t v : w.verts) {
        for (int c = 0; c < 5; ++c) sl[c][COORD[v][c]]++;
    }
    for (int c = 0; c < 5; ++c) {
        std::sort(sl[c].begin(), sl[c].end());
        if (sl[c][0] < min_sl) min_sl = sl[c][0];
    }
    std::sort(sl.begin(), sl.end());
    uint64_t h = 1469598103934665603ULL;
    for (int c = 0; c < 5; ++c) {
        for (int r = 0; r < 7; ++r) {
            h ^= static_cast<uint64_t>(sl[c][r] + 1);
            h *= 1099511628211ULL;
        }
    }
    w.min_1d_slice = min_sl;
    w.slice_hash = h;
    return w;
}

int main(int argc, char** argv) {
    double duration_sec = (argc > 1) ? std::atof(argv[1]) : 45.0;
    std::string out_path = (argc > 2) ? argv[2] : "d5_nonbase_pool.json";

    init_graph();
    int nthreads = omp_get_max_threads();
    if (nthreads > 12) nthreads = 12;
    omp_set_num_threads(nthreads);

    std::printf("[d5_dls_ball_forge] Starting %d threads for %.1fs -> %s\n",
                nthreads, duration_sec, out_path.c_str());
    std::fflush(stdout);

    auto t0 = std::chrono::steady_clock::now();
    std::mutex pool_mtx;
    std::vector<SavedWitness> pool; // distinct by (size, slice_hash)
    std::vector<std::vector<uint16_t>> elite_sets;
    std::atomic<int> global_best{0};
    std::atomic<uint64_t> total_steps{0};
    std::atomic<uint64_t> total_ball_gains{0};
    std::atomic<uint64_t> total_12_gains{0};

    auto register_set = [&](const std::vector<uint16_t>& verts, const std::string& mode, int tid) {
        int sz = static_cast<int>(verts.size());
        if (sz < 330) return;
        SavedWitness w = make_witness(verts, mode);
        std::lock_guard<std::mutex> lk(pool_mtx);
        // Check duplicate by (size, slice_hash)
        bool dup = false;
        for (const auto& e : pool) {
            if (e.size == w.size && e.slice_hash == w.slice_hash) {
                dup = true;
                break;
            }
        }
        if (!dup) {
            if (pool.size() < 80 || sz >= global_best.load() - 4) {
                pool.push_back(w);
                std::sort(pool.begin(), pool.end(), [](const SavedWitness& a, const SavedWitness& b) {
                    return a.size > b.size;
                });
                if (pool.size() > 80) pool.resize(80);
            }
        }
        if (elite_sets.size() < 24) {
            elite_sets.push_back(w.verts);
        } else if (sz >= global_best.load() - 2) {
            elite_sets[tid % elite_sets.size()] = w.verts;
        }
        if (sz > global_best.load()) {
            global_best.store(sz);
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::printf("  [%.1fs] T%02d (%s) NEW GLOBAL BEST |S|=%d (raw_inv=%d, min1d=%d, hash=%016llx, pool=%zu)\n",
                        el, tid, mode.c_str(), sz, w.raw_inv, w.min_1d_slice,
                        static_cast<unsigned long long>(w.slice_hash), pool.size());
            std::fflush(stdout);
        }
    };

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        // Threads 0..7: unconstrained full-torus; Threads 8..11: chiral-biased (soft repulsion on -x)
        bool chiral = (tid >= 8);
        int cw = chiral ? (4 + (tid - 8) * 3) : 0;
        std::string mode = chiral ? "chiral_biased" : "unconstrained";

        WorkerState ws(0xC7500001ULL + tid * 0x9E3779B97F4A7C15ULL, chiral, cw);
        ws.greedy_fill();

        int local_best = static_cast<int>(ws.S_list.size());
        std::vector<uint16_t> local_best_verts = ws.S_list;
        uint64_t steps = 0;
        int stag = 0;
        int round = 0;

        while (true) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (el >= duration_sec) break;
            ++round;

            // 1. Exhaustive (1,2) augmentations until none left
            while (ws.try_12_augment()) {
                total_12_gains.fetch_add(1, std::memory_order_relaxed);
                stag = 0;
            }

            // 2. DLS Plateau Walk burst (proper patience for 16,807-vertex graph!)
            int tourney = 12 + (tid % 4) * 8;
            for (int p = 0; p < 600; ++p) {
                ++steps;
                if (ws.plateau_step(tourney)) {
                    stag = 0;
                    while (ws.try_12_augment()) {
                        total_12_gains.fetch_add(1, std::memory_order_relaxed);
                    }
                }
                if ((p & 63) == 63) {
                    if (ws.try_12_augment()) {
                        total_12_gains.fetch_add(1, std::memory_order_relaxed);
                        stag = 0;
                    }
                }
            }

            // 3. Exact 128-bit Ball-Ruin-and-Recreate ((k, k+1) + (k, k) tunneling!)
            int sz_now = static_cast<int>(ws.S_list.size());
            if (sz_now >= 335) {
                int ball_trials = (sz_now >= 352) ? 10 : 4;
                for (int b = 0; b < ball_trials; ++b) {
                    int k_r = 5 + static_cast<int>(ws.rng.next_u32(7)); // k = 5..11
                    int r = ws.exact_ball_ruin(k_r, 8000, true);
                    if (r == 1) {
                        total_ball_gains.fetch_add(1, std::memory_order_relaxed);
                        stag = 0;
                        while (ws.try_12_augment()) {
                            total_12_gains.fetch_add(1, std::memory_order_relaxed);
                        }
                    }
                }
            }

            sz_now = static_cast<int>(ws.S_list.size());
            if (sz_now > local_best) {
                local_best = sz_now;
                local_best_verts = ws.S_list;
                stag = 0;
            } else {
                ++stag;
            }

            if (sz_now >= 335 && (sz_now >= global_best.load() - 4 || sz_now >= local_best)) {
                register_set(ws.S_list, mode, tid);
            }

            // Breakout penalty update
            ws.bump_penalties();

            // Stagnation escapes: wait 350 rounds (~210k plateau moves + ~1400 ball ruins) before perturbing!
            int stag_limit = 250 + (tid % 4) * 150;
            if (stag >= stag_limit) {
                stag = 0;
                uint64_t rmod = ws.rng.next_u32(10);
                if (rmod < 5) {
                    // Reload local best + small-to-medium perturb
                    ws.load_set(local_best_verts);
                    ws.perturb(4 + static_cast<int>(ws.rng.next_u32(16)));
                } else if (rmod < 8) {
                    // Memetic crossover with a random elite set
                    std::vector<uint16_t> other;
                    {
                        std::lock_guard<std::mutex> lk(pool_mtx);
                        if (!elite_sets.empty()) {
                            other = elite_sets[ws.rng.next_u32(elite_sets.size())];
                        }
                    }
                    if (!other.empty()) {
                        ws.crossover_from(local_best_verts, other);
                    } else {
                        ws.perturb(12);
                    }
                } else {
                    // Soft penalty reset + bigger kick without throwing away good crystal
                    for (int v = 0; v < N; ++v) ws.pen[v] >>= 2;
                    ws.perturb(25 + static_cast<int>(ws.rng.next_u32(25)));
                }
            }
        }
        total_steps.fetch_add(steps, std::memory_order_relaxed);
    }

    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("[d5_dls_ball_forge] Done in %.1fs | best=%d | steps=%llu | 12_gains=%llu | ball_gains=%llu | saved=%zu\n",
                el, global_best.load(),
                static_cast<unsigned long long>(total_steps.load()),
                static_cast<unsigned long long>(total_12_gains.load()),
                static_cast<unsigned long long>(total_ball_gains.load()),
                pool.size());

    // Verify all witnesses before saving
    std::vector<SavedWitness> verified;
    for (const auto& w : pool) {
        if (verify_independent(w.verts)) {
            verified.push_back(w);
        } else {
            std::printf("  ERROR: invalid witness detected and dropped!\n");
        }
    }

    std::ofstream ofs(out_path);
    ofs << "{\n  \"d\": 5,\n  \"elapsed_sec\": " << el
        << ",\n  \"global_best\": " << global_best.load()
        << ",\n  \"witnesses\": [\n";
    for (size_t i = 0; i < verified.size(); ++i) {
        const auto& w = verified[i];
        ofs << "    {\"size\": " << w.size
            << ", \"raw_inv\": " << w.raw_inv
            << ", \"min_1d_slice\": " << w.min_1d_slice
            << ", \"mode\": \"" << w.mode << "\""
            << ", \"slice_hash\": \"" << std::hex << w.slice_hash << std::dec << "\""
            << ", \"vertices\": [";
        for (size_t j = 0; j < w.verts.size(); ++j) {
            if (j) ofs << ",";
            ofs << w.verts[j];
        }
        ofs << "]}" << (i + 1 < verified.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    ofs.close();
    std::printf("[d5_dls_ball_forge] Wrote %zu verified witnesses to %s\n", verified.size(), out_path.c_str());
    return 0;
}
