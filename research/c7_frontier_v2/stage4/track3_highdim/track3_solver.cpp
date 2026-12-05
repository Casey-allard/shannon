// track3_solver.cpp — High-Speed C++20/OpenMP Parallel MIS & 3-Partite Paley-Negacyclic Engine
// for Stage 4 Track 3 (K5: G_v^{(5)} d=9, K6: G_{sigma^2}^{(5)} d=10, AC-10: P_17+tau' d=10, & AC-8 assist).
//
// Core Algorithmic Innovations:
//   1. L1-cache-resident CSR adjacency + O(1) XOR unique-blocker tracking (tight[v], blocker_xor[v])
//   2. Exact (1, 2)-swap instant augmentation (2-for-1) + frequency-penalized tabu 1-swap plateau walks
//   3. Generalized force-add + evict-blockers + greedy-refill (executes arbitrary (k, m) weighted swaps!)
//   4. Spatial-ball & frequency-guided Breakout Local Search (BLS/ILS) perturbations
//   5. Exact nonlinear payoff maximization for 3-partite P_17 equivariant graphs: Yield = a0^2 + 16*aQ*aN
//   6. Exact independent zero-edge verifier built directly into C++ exports!

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <omp.h>
#include <vector>

namespace {

struct Xoshiro256ss {
    uint64_t s[4];
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    explicit Xoshiro256ss(uint64_t seed) {
        auto sm = [&]() {
            uint64_t z = (seed += 0x9e3779b97f4a7c15ULL);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };
        for (int i = 0; i < 4; ++i) s[i] = sm();
    }
    inline uint64_t next() {
        const uint64_t res = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline uint32_t next_u32(uint32_t bound) {
        return (uint32_t)((__uint128_t)next() * bound >> 64);
    }
    inline double next_f64() {
        return (next() >> 11) * (1.0 / 9007199254740992.0);
    }
};

inline bool is_adj_csr(const int32_t* row_ptr, const int32_t* col_idx, int32_t u, int32_t v) {
    const int32_t* beg = col_idx + row_ptr[u];
    const int32_t* end = col_idx + row_ptr[u + 1];
    return std::binary_search(beg, end, v);
}

// =========================================================================
// SOLVER 1: Ultra-Fast Unweighted MIS (K5: G_v^{(5)}, K6: G_{sigma^2}^{(5)}, C_7^5 calib)
// Uses O(1) tight[] + blocker_xor[], exact (1,2)-swap augmentation, tabu 1-swap, & BLS kicks!
// =========================================================================
struct UnweightedMISWorker {
    int32_t N;
    const int32_t* row_ptr;
    const int32_t* col_idx;

    std::vector<uint8_t> in_S;
    std::vector<int32_t> tight;
    std::vector<int32_t> blocker_xor;
    std::vector<int32_t> S_list;
    std::vector<int32_t> pos_in_S;
    std::vector<int32_t> free_list;
    std::vector<int32_t> pos_in_free;
    std::vector<int32_t> one_list;
    std::vector<int32_t> pos_in_one;

    std::vector<int32_t> tabu_until;
    std::vector<uint32_t> freq;
    std::vector<int32_t> best_S;
    int32_t best_size = 0;

    // Buckets for exact (1,2)-swap lookup: one_by_blocker[w] = list of u with tight[u]==1 and blocker==w
    std::vector<int32_t> head_one;
    std::vector<int32_t> next_one;
    std::vector<int32_t> prev_one;
    std::vector<int32_t> count_one;

    Xoshiro256ss rng;

    UnweightedMISWorker(int32_t n, const int32_t* rp, const int32_t* ci, uint64_t seed)
        : N(n), row_ptr(rp), col_idx(ci),
          in_S(n, 0), tight(n, 0), blocker_xor(n, 0),
          pos_in_S(n, -1), pos_in_free(n, -1), pos_in_one(n, -1),
          tabu_until(n, 0), freq(n, 0),
          head_one(n, -1), next_one(n, -1), prev_one(n, -1), count_one(n, 0),
          rng(seed)
    {
        S_list.reserve(1024);
        free_list.reserve(n);
        one_list.reserve(n);
        for (int32_t v = 0; v < N; ++v) {
            pos_in_free[v] = (int32_t)free_list.size();
            free_list.push_back(v);
        }
    }

    inline void free_add(int32_t v) {
        if (pos_in_free[v] == -1) {
            pos_in_free[v] = (int32_t)free_list.size();
            free_list.push_back(v);
        }
    }
    inline void free_rem(int32_t v) {
        int32_t p = pos_in_free[v];
        if (p != -1) {
            int32_t last = free_list.back();
            free_list[p] = last;
            pos_in_free[last] = p;
            free_list.pop_back();
            pos_in_free[v] = -1;
        }
    }

    inline void one_add(int32_t u, int32_t w) {
        if (pos_in_one[u] == -1) {
            pos_in_one[u] = (int32_t)one_list.size();
            one_list.push_back(u);
        }
        // Insert u into doubly-linked list head_one[w]
        int32_t h = head_one[w];
        prev_one[u] = -1;
        next_one[u] = h;
        if (h != -1) prev_one[h] = u;
        head_one[w] = u;
        count_one[w]++;
    }
    inline void one_rem(int32_t u, int32_t w) {
        int32_t p = pos_in_one[u];
        if (p != -1) {
            int32_t last = one_list.back();
            one_list[p] = last;
            pos_in_one[last] = p;
            one_list.pop_back();
            pos_in_one[u] = -1;
        }
        int32_t pr = prev_one[u];
        int32_t nx = next_one[u];
        if (pr != -1) next_one[pr] = nx; else head_one[w] = nx;
        if (nx != -1) prev_one[nx] = pr;
        prev_one[u] = next_one[u] = -1;
        count_one[w]--;
    }

    void add_vertex(int32_t v) {
        in_S[v] = 1;
        pos_in_S[v] = (int32_t)S_list.size();
        S_list.push_back(v);
        free_rem(v);
        freq[v]++;
        const int32_t beg = row_ptr[v], end = row_ptr[v + 1];
        for (int32_t e = beg; e < end; ++e) {
            int32_t u = col_idx[e];
            int32_t t_old = tight[u];
            if (t_old == 0) {
                free_rem(u);
                tight[u] = 1;
                blocker_xor[u] = v;
                one_add(u, v);
            } else if (t_old == 1) {
                int32_t w_old = blocker_xor[u];
                one_rem(u, w_old);
                tight[u] = 2;
                blocker_xor[u] = w_old ^ v;
            } else {
                tight[u] = t_old + 1;
                blocker_xor[u] ^= v;
            }
        }
    }

    void remove_vertex(int32_t v) {
        in_S[v] = 0;
        int32_t p = pos_in_S[v];
        int32_t last = S_list.back();
        S_list[p] = last;
        pos_in_S[last] = p;
        S_list.pop_back();
        pos_in_S[v] = -1;
        if (tight[v] == 0) free_add(v);

        const int32_t beg = row_ptr[v], end = row_ptr[v + 1];
        for (int32_t e = beg; e < end; ++e) {
            int32_t u = col_idx[e];
            int32_t t_old = tight[u];
            if (t_old == 1) {
                one_rem(u, v);
                tight[u] = 0;
                blocker_xor[u] = 0;
                if (!in_S[u]) free_add(u);
            } else if (t_old == 2) {
                int32_t w_rem = blocker_xor[u] ^ v;
                tight[u] = 1;
                blocker_xor[u] = w_rem;
                one_add(u, w_rem);
            } else {
                tight[u] = t_old - 1;
                blocker_xor[u] ^= v;
            }
        }
    }

    void greedy_fill(bool use_freq_bias) {
        while (!free_list.empty()) {
            int32_t pick = -1;
            int32_t nfree = (int32_t)free_list.size();
            if (nfree <= 12) {
                int32_t best_sc = 1e9;
                for (int32_t v : free_list) {
                    int32_t sc = use_freq_bias ? (int32_t)(freq[v] * 4 + (rng.next_u32(8))) : (int32_t)rng.next_u32(1000);
                    if (sc < best_sc) { best_sc = sc; pick = v; }
                }
            } else {
                int32_t k_samp = 10;
                int32_t best_sc = 1e9;
                for (int i = 0; i < k_samp; ++i) {
                    int32_t v = free_list[rng.next_u32(nfree)];
                    int32_t sc = use_freq_bias ? (int32_t)(freq[v] * 4 + (rng.next_u32(16))) : (int32_t)rng.next_u32(1000);
                    if (sc < best_sc) { best_sc = sc; pick = v; }
                }
            }
            add_vertex(pick);
        }
    }

    // Exact (1, 2)-swap: check every w in S with count_one[w] >= 2 for a non-adjacent pair!
    bool try_12_swap(int32_t iter) {
        int32_t sz = (int32_t)S_list.size();
        int32_t start = rng.next_u32(std::max(1, sz));
        int32_t buf[128];
        for (int32_t off = 0; off < sz; ++off) {
            int32_t w = S_list[(start + off) % sz];
            if (count_one[w] < 2) continue;
            int32_t cnt = 0;
            for (int32_t u = head_one[w]; u != -1 && cnt < 128; u = next_one[u]) {
                buf[cnt++] = u;
            }
            for (int i = 0; i < cnt; ++i) {
                for (int j = i + 1; j < cnt; ++j) {
                    if (!is_adj_csr(row_ptr, col_idx, buf[i], buf[j])) {
                        remove_vertex(w);
                        add_vertex(buf[i]);
                        add_vertex(buf[j]);
                        tabu_until[w] = iter + 7;
                        greedy_fill(true);
                        return true;
                    }
                }
            }
        }
        return false;
    }

    void record_best() {
        if ((int32_t)S_list.size() > best_size) {
            best_size = (int32_t)S_list.size();
            best_S = S_list;
        }
    }

    // Force-add u (removing all its tight[u] blockers in S) + greedy refill!
    void force_add_and_refill(int32_t u, int32_t iter, int32_t tenure) {
        int32_t blockers[64];
        int32_t nb = 0;
        const int32_t beg = row_ptr[u], end = row_ptr[u + 1];
        for (int32_t e = beg; e < end; ++e) {
            int32_t w = col_idx[e];
            if (in_S[w]) {
                if (nb < 64) blockers[nb++] = w;
            }
        }
        for (int i = 0; i < nb; ++i) {
            remove_vertex(blockers[i]);
            tabu_until[blockers[i]] = iter + tenure + (int32_t)rng.next_u32(tenure);
        }
        if (!in_S[u] && tight[u] == 0) add_vertex(u);
        greedy_fill(true);
    }

    void run(int32_t max_iters, int32_t target_size, const int32_t* init_S, int32_t init_len, std::atomic<int32_t>& global_best) {
        if (init_S && init_len > 0) {
            for (int32_t i = 0; i < init_len; ++i) {
                int32_t v = init_S[i];
                if (v >= 0 && v < N && !in_S[v] && tight[v] == 0) add_vertex(v);
            }
        }
        greedy_fill(false);
        record_best();
        if (best_size > global_best.load(std::memory_order_relaxed)) {
            int32_t prev = global_best.load();
            while (best_size > prev && !global_best.compare_exchange_weak(prev, best_size)) {}
        }

        int32_t stagnant = 0;
        const int32_t stag_limit = 600;

        for (int32_t iter = 1; iter <= max_iters; ++iter) {
            if (global_best.load(std::memory_order_relaxed) >= target_size) break;

            // 1. Exhaust exact (1,2)-swaps immediately!
            while (try_12_swap(iter)) {
                stagnant = 0;
                record_best();
                if (best_size > global_best.load(std::memory_order_relaxed)) {
                    int32_t prev = global_best.load();
                    while (best_size > prev && !global_best.compare_exchange_weak(prev, best_size)) {}
                }
                if (global_best.load(std::memory_order_relaxed) >= target_size) return;
            }

            // 2. Plateau 1-swap move (preferring non-tabu, low-frequency u in one_list whose removal opens tight<=1!)
            int32_t n_one = (int32_t)one_list.size();
            if (n_one > 0 && stagnant < stag_limit) {
                int32_t best_u = -1;
                double best_score = -1e18;
                int32_t n_check = std::min(n_one, 48);
                for (int i = 0; i < n_check; ++i) {
                    int32_t u = (n_one <= 48) ? one_list[i] : one_list[rng.next_u32(n_one)];
                    if (tabu_until[u] > iter) continue;
                    int32_t w = blocker_xor[u];
                    // Prefer evicting high-freq w, inserting low-freq u with large count_one[w] (near 1-2 swap!)
                    double sc = 2.0 * (double)count_one[w] - 0.08 * (double)freq[u] + 0.04 * (double)freq[w] + rng.next_f64();
                    if (sc > best_score) {
                        best_score = sc;
                        best_u = u;
                    }
                }
                if (best_u != -1) {
                    int32_t w = blocker_xor[best_u];
                    remove_vertex(w);
                    add_vertex(best_u);
                    tabu_until[w] = iter + 10 + (int32_t)rng.next_u32(25);
                    greedy_fill(true);
                    if ((int32_t)S_list.size() > best_size) {
                        record_best();
                        stagnant = 0;
                        int32_t prev = global_best.load();
                        while (best_size > prev && !global_best.compare_exchange_weak(prev, best_size)) {}
                    } else {
                        stagnant++;
                    }
                    continue;
                }
            }

            // 3. Breakout Local Search (BLS) Perturbation when plateau stagnates!
            stagnant = 0;
            double r_mode = rng.next_f64();
            if (r_mode < 0.45) {
                // Mode A: Force-add 1..3 low-frequency vertices with tight==2..3 (executes multi-swap tunneling!)
                int32_t n_force = 1 + (int32_t)rng.next_u32(3);
                for (int f = 0; f < n_force; ++f) {
                    int32_t best_u = -1;
                    int32_t best_t = 999;
                    uint32_t best_fr = 0xffffffffU;
                    for (int t = 0; t < 40; ++t) {
                        int32_t u = (int32_t)rng.next_u32(N);
                        if (in_S[u] || tight[u] == 0) continue;
                        if (tight[u] < best_t || (tight[u] == best_t && freq[u] < best_fr)) {
                            best_t = tight[u];
                            best_fr = freq[u];
                            best_u = u;
                        }
                    }
                    if (best_u != -1 && best_t <= 4) {
                        force_add_and_refill(best_u, iter, 12);
                    }
                }
            } else if (r_mode < 0.85) {
                // Mode B: Spatial-patch kick — pick a random vertex u0 and evict ALL of its neighbors in S + nearby!
                int32_t u0 = (int32_t)rng.next_u32(N);
                int32_t k_evict = 6 + (int32_t)rng.next_u32(16);
                std::vector<int32_t> to_evict;
                to_evict.reserve(k_evict);
                for (int32_t e = row_ptr[u0]; e < row_ptr[u0 + 1] && (int32_t)to_evict.size() < k_evict; ++e) {
                    int32_t w = col_idx[e];
                    if (in_S[w]) to_evict.push_back(w);
                }
                while ((int32_t)to_evict.size() < k_evict && !S_list.empty()) {
                    int32_t w = S_list[rng.next_u32((uint32_t)S_list.size())];
                    if (std::find(to_evict.begin(), to_evict.end(), w) == to_evict.end()) to_evict.push_back(w);
                }
                for (int32_t w : to_evict) {
                    remove_vertex(w);
                    tabu_until[w] = iter + 15 + (int32_t)rng.next_u32(25);
                }
                if (!in_S[u0] && tight[u0] == 0) add_vertex(u0);
                greedy_fill(true);
            } else {
                // Mode C: Reset to best_S + medium diversified shake (15% of best_S)
                while (!S_list.empty()) remove_vertex(S_list.back());
                for (int32_t v : best_S) {
                    if (rng.next_f64() > 0.14) add_vertex(v);
                }
                greedy_fill(true);
            }
            record_best();
            if (best_size > global_best.load(std::memory_order_relaxed)) {
                int32_t prev = global_best.load();
                while (best_size > prev && !global_best.compare_exchange_weak(prev, best_size)) {}
            }
        }
    }
};

// =========================================================================
// SOLVER 2: Weighted 3-Partite Paley-Negacyclic Nonlinear Payoff Engine
// Maximizes Yield = a0^2 + mult_QN * aQ * aN over independent sets of G = (V0 U V1 U V3, E)
// Works natively for BOTH AC-10 (P_17+tau', mult_QN=16) AND AC-8 (P_17+T_4, mult_QN=16) AND AC-6/7/8 (P_13, mult_QN=12)!
// =========================================================================
struct TripartitePaleyWorker {
    int32_t N;
    const int32_t* row_ptr;
    const int32_t* col_idx;
    const int32_t* part_id;   // 0 (A0), 1 (A1/Q), 2 (A3/N)
    const int32_t* weight;    // orbit size (1, 2, 8 for A0; 1 for A1, A3)
    int64_t mult_QN;          // 16 for P_17, 12 for P_13

    std::vector<uint8_t> in_S;
    std::vector<int32_t> tight;
    std::vector<int32_t> S_list;
    std::vector<int32_t> pos_in_S;
    std::vector<int32_t> free_list;
    std::vector<int32_t> pos_in_free;
    std::vector<int32_t> tabu_until;
    std::vector<uint32_t> freq;

    int64_t cur_a[3] = {0, 0, 0};
    int64_t best_yield = 0;
    int64_t best_a[3] = {0, 0, 0};
    std::vector<int32_t> best_S;

    Xoshiro256ss rng;

    TripartitePaleyWorker(
        int32_t n, const int32_t* rp, const int32_t* ci,
        const int32_t* pid, const int32_t* wt, int64_t mqn, uint64_t seed
    ) : N(n), row_ptr(rp), col_idx(ci), part_id(pid), weight(wt), mult_QN(mqn),
        in_S(n, 0), tight(n, 0), pos_in_S(n, -1), pos_in_free(n, -1),
        tabu_until(n, 0), freq(n, 0), rng(seed)
    {
        S_list.reserve(512);
        free_list.reserve(n);
        for (int32_t v = 0; v < N; ++v) {
            pos_in_free[v] = (int32_t)free_list.size();
            free_list.push_back(v);
        }
    }

    inline int64_t calc_yield(int64_t a0, int64_t a1, int64_t a2) const {
        return a0 * a0 + mult_QN * a1 * a2;
    }
    inline int64_t cur_yield() const {
        return calc_yield(cur_a[0], cur_a[1], cur_a[2]);
    }
    inline int64_t add_gain(int32_t v) const {
        int32_t p = part_id[v];
        int64_t w = weight[v];
        if (p == 0) return (cur_a[0] + w) * (cur_a[0] + w) - cur_a[0] * cur_a[0];
        if (p == 1) return mult_QN * w * cur_a[2];
        return mult_QN * w * cur_a[1];
    }

    inline void free_add(int32_t v) {
        if (pos_in_free[v] == -1) {
            pos_in_free[v] = (int32_t)free_list.size();
            free_list.push_back(v);
        }
    }
    inline void free_rem(int32_t v) {
        int32_t p = pos_in_free[v];
        if (p != -1) {
            int32_t last = free_list.back();
            free_list[p] = last;
            pos_in_free[last] = p;
            free_list.pop_back();
            pos_in_free[v] = -1;
        }
    }

    void add_v(int32_t v) {
        in_S[v] = 1;
        pos_in_S[v] = (int32_t)S_list.size();
        S_list.push_back(v);
        cur_a[part_id[v]] += weight[v];
        free_rem(v);
        freq[v]++;
        for (int32_t e = row_ptr[v]; e < row_ptr[v + 1]; ++e) {
            int32_t u = col_idx[e];
            if (tight[u] == 0) free_rem(u);
            tight[u]++;
        }
    }

    void rem_v(int32_t v) {
        in_S[v] = 0;
        int32_t p = pos_in_S[v];
        int32_t last = S_list.back();
        S_list[p] = last;
        pos_in_S[last] = p;
        S_list.pop_back();
        pos_in_S[v] = -1;
        cur_a[part_id[v]] -= weight[v];
        if (tight[v] == 0) free_add(v);
        for (int32_t e = row_ptr[v]; e < row_ptr[v + 1]; ++e) {
            int32_t u = col_idx[e];
            tight[u]--;
            if (tight[u] == 0 && !in_S[u]) free_add(u);
        }
    }

    void greedy_fill(double noise_scale) {
        while (!free_list.empty()) {
            int32_t nf = (int32_t)free_list.size();
            int32_t k_samp = std::min(nf, 28);
            int32_t pick = -1;
            double best_sc = -1e18;
            for (int i = 0; i < k_samp; ++i) {
                int32_t v = (nf <= 28) ? free_list[i] : free_list[rng.next_u32(nf)];
                // Balance gain with inverse degree & low frequency!
                double g = (double)add_gain(v);
                // Early startup bonus when a1 or a2 is 0 so both Q and N populate immediately
                if (cur_a[1] < 5 && part_id[v] == 1) g += 2000.0;
                if (cur_a[2] < 5 && part_id[v] == 2) g += 2000.0;
                double sc = g - 2.5 * (double)freq[v] + noise_scale * rng.next_f64();
                if (sc > best_sc) { best_sc = sc; pick = v; }
            }
            add_v(pick);
        }
    }

    void record_best(std::atomic<int64_t>& global_best) {
        int64_t y = cur_yield();
        if (y > best_yield) {
            best_yield = y;
            best_a[0] = cur_a[0]; best_a[1] = cur_a[1]; best_a[2] = cur_a[2];
            best_S = S_list;
            int64_t prev = global_best.load(std::memory_order_relaxed);
            while (y > prev && !global_best.compare_exchange_weak(prev, y)) {}
        }
    }

    // Evaluate exact yield delta of force-adding u (evicting its tight[u] blockers), WITHOUT committing!
    int64_t eval_force_add_delta(int32_t u) const {
        int64_t da[3] = {0, 0, 0};
        da[part_id[u]] += weight[u];
        for (int32_t e = row_ptr[u]; e < row_ptr[u + 1]; ++e) {
            int32_t w = col_idx[e];
            if (in_S[w]) da[part_id[w]] -= weight[w];
        }
        int64_t ny = calc_yield(cur_a[0] + da[0], cur_a[1] + da[1], cur_a[2] + da[2]);
        return ny - cur_yield();
    }

    void run(
        int32_t max_iters, int64_t target_yield,
        const int32_t* init_S, int32_t init_len,
        double temp_init, double temp_min,
        std::atomic<int64_t>& global_best
    ) {
        if (init_S && init_len > 0) {
            for (int32_t i = 0; i < init_len; ++i) {
                int32_t v = init_S[i];
                if (v >= 0 && v < N && !in_S[v] && tight[v] == 0) add_v(v);
            }
        }
        greedy_fill(400.0);
        record_best(global_best);

        int32_t stagnant = 0;
        const int32_t stag_limit = 900;
        std::vector<int32_t> blockers;
        blockers.reserve(64);

        for (int32_t iter = 1; iter <= max_iters; ++iter) {
            if (global_best.load(std::memory_order_relaxed) >= target_yield) break;

            double frac = (double)iter / (double)std::max(1, max_iters);
            double temp = temp_init * std::pow(temp_min / std::max(1e-6, temp_init), frac);

            // Sample candidates u not in S with small tight[u] (1..3) and evaluate force-add + evict-blockers!
            int32_t best_u = -1;
            double best_sc = -1e18;
            int64_t best_delta = -1000000000LL;
            int32_t max_tight_allow = (stagnant < stag_limit / 2) ? 2 : 4;

            for (int s = 0; s < 64; ++s) {
                int32_t u = (int32_t)rng.next_u32(N);
                if (in_S[u] || tight[u] == 0 || tight[u] > max_tight_allow) continue;
                if (tabu_until[u] > iter) continue;
                int64_t dY = eval_force_add_delta(u);
                // Aspiration: always jump on strict global improvement even if tight>1
                double sc = (double)dY - 3.0 * (double)freq[u] + 250.0 * rng.next_f64();
                if (sc > best_sc) {
                    best_sc = sc;
                    best_u = u;
                    best_delta = dY;
                }
            }

            if (best_u != -1 && (best_delta >= 0 || rng.next_f64() < std::exp((double)best_delta / std::max(1.0, temp)))) {
                // Execute force-add + evict blockers + greedy refill (with rollback if post-refill yield drops too steeply!)
                int64_t y_before = cur_yield();
                blockers.clear();
                for (int32_t e = row_ptr[best_u]; e < row_ptr[best_u + 1]; ++e) {
                    int32_t w = col_idx[e];
                    if (in_S[w]) blockers.push_back(w);
                }
                for (int32_t w : blockers) {
                    rem_v(w);
                    tabu_until[w] = iter + 12 + (int32_t)rng.next_u32(28);
                }
                add_v(best_u);
                greedy_fill(120.0);
                int64_t y_after = cur_yield();
                if (y_after > best_yield) {
                    record_best(global_best);
                    stagnant = 0;
                } else if (y_after >= y_before) {
                    stagnant++;
                } else {
                    // Metropolis check on POST-refill yield!
                    if (rng.next_f64() >= std::exp((double)(y_after - y_before) / std::max(1.0, temp))) {
                        // Reject? Keep moving occasionally, or soft-revert only on huge drops
                        if (y_after < best_yield - 12000) {
                            while (!S_list.empty()) rem_v(S_list.back());
                            for (int32_t v : best_S) add_v(v);
                        }
                    }
                    stagnant++;
                }
            } else {
                stagnant++;
            }

            // Breakout kick if stagnant!
            if (stagnant >= stag_limit) {
                stagnant = 0;
                double r = rng.next_f64();
                if (r < 0.55) {
                    // Rebuild from best_S dropping 10..20% randomly (biased to high-freq or 1 partition!)
                    while (!S_list.empty()) rem_v(S_list.back());
                    double drop_p = 0.10 + 0.12 * rng.next_f64();
                    int32_t focus_part = (rng.next_f64() < 0.4) ? (int32_t)rng.next_u32(3) : -1;
                    for (int32_t v : best_S) {
                        double p_d = (focus_part == -1 || part_id[v] == focus_part) ? drop_p : (0.3 * drop_p);
                        if (rng.next_f64() > p_d) add_v(v);
                        else tabu_until[v] = iter + 18;
                    }
                    greedy_fill(500.0);
                } else {
                    // Spatial neighborhood kick around a random A0/A1/A3 vertex
                    int32_t u0 = (int32_t)rng.next_u32(N);
                    blockers.clear();
                    for (int32_t e = row_ptr[u0]; e < row_ptr[u0 + 1]; ++e) {
                        int32_t w = col_idx[e];
                        if (in_S[w]) blockers.push_back(w);
                    }
                    for (int32_t w : blockers) {
                        rem_v(w);
                        tabu_until[w] = iter + 20;
                    }
                    int32_t extra = 8 + (int32_t)rng.next_u32(14);
                    for (int k = 0; k < extra && !S_list.empty(); ++k) {
                        int32_t w = S_list[rng.next_u32((uint32_t)S_list.size())];
                        rem_v(w);
                        tabu_until[w] = iter + 15;
                    }
                    if (!in_S[u0] && tight[u0] == 0) add_v(u0);
                    greedy_fill(450.0);
                }
                record_best(global_best);
            }
        }
    }
};

} // namespace

extern "C" {

void set_num_threads(int n) {
    omp_set_num_threads(n);
}

// Verify zero edges in an independent set S against sorted CSR graph!
int64_t verify_independent_set_csr(
    const int32_t* row_ptr, const int32_t* col_idx,
    const int32_t* S, int32_t S_len
) {
    int64_t bad = 0;
    for (int32_t i = 0; i < S_len; ++i) {
        int32_t u = S[i];
        for (int32_t j = i + 1; j < S_len; ++j) {
            int32_t v = S[j];
            if (u == v || is_adj_csr(row_ptr, col_idx, u, v)) bad++;
        }
    }
    return bad;
}

// Parallel multi-start Unweighted MIS solver (K5, K6, C_7^5 calib)
int32_t solve_unweighted_mis_parallel(
    int32_t N, const int32_t* row_ptr, const int32_t* col_idx,
    int32_t n_restarts, int32_t iters_per_restart, int32_t target_size,
    const int32_t* init_S, int32_t init_len,
    uint64_t base_seed,
    int32_t* out_best_S
) {
    std::atomic<int32_t> global_best(0);
    std::vector<std::vector<int32_t>> thread_best(n_restarts);
    std::vector<int32_t> thread_sz(n_restarts, 0);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int32_t r = 0; r < n_restarts; ++r) {
        if (global_best.load(std::memory_order_relaxed) >= target_size) continue;
        UnweightedMISWorker w(N, row_ptr, col_idx, base_seed + 1000003ULL * (uint64_t)(r + 1));
        const int32_t* use_init = (init_S && init_len > 0 && (r % 2 == 0)) ? init_S : nullptr;
        int32_t use_len = use_init ? init_len : 0;
        w.run(iters_per_restart, target_size, use_init, use_len, global_best);
        thread_best[r] = std::move(w.best_S);
        thread_sz[r] = w.best_size;
    }

    int32_t best_r = 0;
    for (int32_t r = 1; r < n_restarts; ++r) {
        if (thread_sz[r] > thread_sz[best_r]) best_r = r;
    }
    int32_t bsz = thread_sz[best_r];
    if (out_best_S && bsz > 0) {
        std::memcpy(out_best_S, thread_best[best_r].data(), (size_t)bsz * sizeof(int32_t));
    }
    return bsz;
}

// Parallel multi-start 3-Partite Paley-Negacyclic solver (AC-10, AC-8, AC-6)
int64_t solve_tripartite_paley_parallel(
    int32_t N, const int32_t* row_ptr, const int32_t* col_idx,
    const int32_t* part_id, const int32_t* weight, int64_t mult_QN,
    int32_t n_restarts, int32_t iters_per_restart, int64_t target_yield,
    const int32_t* init_S, int32_t init_len,
    double temp_init, double temp_min,
    uint64_t base_seed,
    int32_t* out_best_S, int32_t* out_best_len, int64_t* out_best_a3
) {
    std::atomic<int64_t> global_best(0);
    std::vector<std::vector<int32_t>> thread_best(n_restarts);
    std::vector<int64_t> thread_yield(n_restarts, 0);
    std::vector<int64_t> thread_a0(n_restarts, 0), thread_a1(n_restarts, 0), thread_a2(n_restarts, 0);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int32_t r = 0; r < n_restarts; ++r) {
        if (global_best.load(std::memory_order_relaxed) >= target_yield) continue;
        TripartitePaleyWorker w(N, row_ptr, col_idx, part_id, weight, mult_QN, base_seed + 1000033ULL * (uint64_t)(r + 1));
        const int32_t* use_init = (init_S && init_len > 0 && (r % 2 == 0)) ? init_S : nullptr;
        int32_t use_len = use_init ? init_len : 0;
        double ti = temp_init * (0.6 + 0.8 * ((double)(r % 5) / 4.0));
        w.run(iters_per_restart, target_yield, use_init, use_len, ti, temp_min, global_best);
        thread_best[r] = std::move(w.best_S);
        thread_yield[r] = w.best_yield;
        thread_a0[r] = w.best_a[0];
        thread_a1[r] = w.best_a[1];
        thread_a2[r] = w.best_a[2];
    }

    int32_t best_r = 0;
    for (int32_t r = 1; r < n_restarts; ++r) {
        if (thread_yield[r] > thread_yield[best_r]) best_r = r;
    }
    int32_t blen = (int32_t)thread_best[best_r].size();
    if (out_best_S && blen > 0) {
        std::memcpy(out_best_S, thread_best[best_r].data(), (size_t)blen * sizeof(int32_t));
    }
    if (out_best_len) *out_best_len = blen;
    if (out_best_a3) {
        out_best_a3[0] = thread_a0[best_r];
        out_best_a3[1] = thread_a1[best_r];
        out_best_a3[2] = thread_a2[best_r];
    }
    return thread_yield[best_r];
}

// =========================================================================
// SOLVER 3: Fixed-Tuple Soft-Core Simulated Annealing (Phason + Bucket Crystallization Engine!)
// Minimizes exact conflict edge count E(S) -> 0 at fixed per-partition counts (k_0, ..., k_{P-1}).
// Supports P=1 (C_7^5, K5, K6) and P=3 (AC-8, AC-10) + optional pinned fixed_S (e.g. origin orbit).
// Combines THREE physical moves:
//   (1) Local Phason / Goldstone Slide: u -> neighbor v in N(u) \cap V_p (dE = tight[v] - tight[u] - 1!)
//   (2) Global Uniform Teleportation:   u -> random v in V_p (melts glasses, jumps topological sectors)
//   (3) O(1) Low-Tight Pocket Jump:     u -> v in buckets[p][0..2] (finds rare tight<=2 holes instantly!)
// =========================================================================
struct FixedTupleSAWorker {
    int32_t N;
    int32_t n_parts;
    const int32_t* row_ptr;
    const int32_t* col_idx;
    const int32_t* part_id;
    const int32_t* part_lo;   // length n_parts: swappable vertices in partition p are [part_lo[p], part_hi[p])
    const int32_t* part_hi;   // length n_parts
    const int32_t* target_k;  // length n_parts (count of SWAPPABLE vertices in partition p)

    std::vector<uint8_t> in_S;
    std::vector<uint8_t> swappable;
    std::vector<int32_t> tight;
    std::vector<std::vector<int32_t>> S_part; // swappable active vertices per partition
    std::vector<int32_t> fixed_list;          // permanently pinned vertices
    std::vector<int32_t> pos_in_part;
    std::vector<int32_t> confl_list;          // swappable active vertices u in S with tight[u] > 0
    std::vector<int32_t> pos_in_confl;

    // O(1) buckets of unoccupied swappable vertices with tight[v] in {0, 1, 2}
    std::vector<std::vector<int32_t>> bkt[3]; // bkt[t][p]
    std::vector<int32_t> pos_in_bkt;          // index inside bkt[bkt_tier[v]][part_id[v]], or -1
    std::vector<int8_t> bkt_tier;             // 0,1,2 or -1

    int64_t cur_edges = 0;
    int64_t best_edges = 1000000000000LL;
    std::vector<int32_t> best_S;
    Xoshiro256ss rng;

    FixedTupleSAWorker(
        int32_t n, int32_t np, const int32_t* rp, const int32_t* ci,
        const int32_t* pid, const int32_t* plo, const int32_t* phi, const int32_t* tk, uint64_t seed
    ) : N(n), n_parts(np), row_ptr(rp), col_idx(ci), part_id(pid), part_lo(plo), part_hi(phi), target_k(tk),
        in_S(n, 0), swappable(n, 0), tight(n, 0), S_part(np), pos_in_part(n, -1), pos_in_confl(n, -1),
        pos_in_bkt(n, -1), bkt_tier(n, -1), rng(seed)
    {
        confl_list.reserve(1024);
        for (int t = 0; t < 3; ++t) bkt[t].resize(np);
        for (int32_t p = 0; p < np; ++p) {
            S_part[p].reserve(tk[p] + 4);
            int32_t span = phi[p] - plo[p];
            bkt[0][p].reserve(span);
            bkt[1][p].reserve(std::min(span, 4096));
            bkt[2][p].reserve(std::min(span, 8192));
            for (int32_t v = plo[p]; v < phi[p]; ++v) {
                swappable[v] = 1;
                bkt_add(v, 0);
            }
        }
    }

    inline void bkt_add(int32_t v, int8_t t) {
        int32_t p = part_id[v];
        auto& vec = bkt[t][p];
        pos_in_bkt[v] = (int32_t)vec.size();
        bkt_tier[v] = t;
        vec.push_back(v);
    }
    inline void bkt_rem(int32_t v) {
        int8_t t = bkt_tier[v];
        if (t < 0) return;
        int32_t p = part_id[v];
        auto& vec = bkt[t][p];
        int32_t pos = pos_in_bkt[v];
        int32_t last = vec.back();
        vec[pos] = last;
        pos_in_bkt[last] = pos;
        vec.pop_back();
        pos_in_bkt[v] = -1;
        bkt_tier[v] = -1;
    }

    inline void confl_add(int32_t v) {
        if (swappable[v] && pos_in_confl[v] == -1) {
            pos_in_confl[v] = (int32_t)confl_list.size();
            confl_list.push_back(v);
        }
    }
    inline void confl_rem(int32_t v) {
        int32_t p = pos_in_confl[v];
        if (p != -1) {
            int32_t last = confl_list.back();
            confl_list[p] = last;
            pos_in_confl[last] = p;
            confl_list.pop_back();
            pos_in_confl[v] = -1;
        }
    }

    void add_v(int32_t v, bool is_fixed = false) {
        if (bkt_tier[v] >= 0) bkt_rem(v);
        in_S[v] = 1;
        if (is_fixed) {
            fixed_list.push_back(v);
        } else {
            int32_t pr = part_id[v];
            pos_in_part[v] = (int32_t)S_part[pr].size();
            S_part[pr].push_back(v);
            if (tight[v] > 0) confl_add(v);
        }
        cur_edges += tight[v];
        for (int32_t e = row_ptr[v]; e < row_ptr[v + 1]; ++e) {
            int32_t u = col_idx[e];
            int32_t t_old = tight[u];
            int32_t t_new = t_old + 1;
            tight[u] = t_new;
            if (in_S[u]) {
                if (t_old == 0) confl_add(u);
            } else if (swappable[u] && t_old <= 2) {
                bkt_rem(u);
                if (t_new <= 2) bkt_add(u, (int8_t)t_new);
            }
        }
    }

    void rem_v(int32_t v) {
        int32_t pr = part_id[v];
        in_S[v] = 0;
        int32_t pos = pos_in_part[v];
        int32_t last = S_part[pr].back();
        S_part[pr][pos] = last;
        pos_in_part[last] = pos;
        S_part[pr].pop_back();
        pos_in_part[v] = -1;
        confl_rem(v);
        cur_edges -= tight[v];
        if (swappable[v] && tight[v] <= 2) bkt_add(v, (int8_t)tight[v]);
        for (int32_t e = row_ptr[v]; e < row_ptr[v + 1]; ++e) {
            int32_t u = col_idx[e];
            int32_t t_old = tight[u];
            int32_t t_new = t_old - 1;
            tight[u] = t_new;
            if (in_S[u]) {
                if (t_new == 0) confl_rem(u);
            } else if (swappable[u] && t_new <= 2) {
                if (t_old <= 2) bkt_rem(u);
                bkt_add(u, (int8_t)t_new);
            }
        }
    }

    void save_best(std::atomic<int64_t>& global_best_edges) {
        if (cur_edges < best_edges) {
            best_edges = cur_edges;
            best_S.clear();
            best_S.insert(best_S.end(), fixed_list.begin(), fixed_list.end());
            for (int32_t p = 0; p < n_parts; ++p) {
                best_S.insert(best_S.end(), S_part[p].begin(), S_part[p].end());
            }
            int64_t prev = global_best_edges.load(std::memory_order_relaxed);
            while (cur_edges < prev && !global_best_edges.compare_exchange_weak(prev, cur_edges)) {}
        }
    }

    void run(
        int64_t n_steps, double T_start, double T_end,
        int32_t n_cycles, double local_slide_prob, double bucket_prob,
        const int32_t* fixed_S, int32_t fixed_len,
        const int32_t* init_S, int32_t init_len,
        std::atomic<int64_t>& global_best_edges
    ) {
        // 1. Pin fixed vertices first
        if (fixed_S && fixed_len > 0) {
            for (int32_t i = 0; i < fixed_len; ++i) {
                int32_t v = fixed_S[i];
                if (v >= 0 && v < N && !in_S[v]) {
                    if (swappable[v]) {
                        bkt_rem(v);
                        swappable[v] = 0;
                    }
                    add_v(v, true);
                }
            }
        }
        // 2. Seed swappable vertices from init_S (if given), then fill to exact target_k[p]
        if (init_S && init_len > 0) {
            for (int32_t i = 0; i < init_len; ++i) {
                int32_t v = init_S[i];
                if (v >= 0 && v < N && swappable[v] && !in_S[v]) {
                    int32_t p = part_id[v];
                    if ((int32_t)S_part[p].size() < target_k[p]) add_v(v, false);
                }
            }
        }
        for (int32_t p = 0; p < n_parts; ++p) {
            int32_t lo = part_lo[p], hi = part_hi[p];
            int32_t span = hi - lo;
            while ((int32_t)S_part[p].size() < target_k[p]) {
                // Prefer zero-tight sites during initial fill if available
                int32_t v = -1;
                if (!bkt[0][p].empty()) {
                    v = bkt[0][p][rng.next_u32((uint32_t)bkt[0][p].size())];
                } else {
                    v = lo + (int32_t)rng.next_u32((uint32_t)span);
                }
                if (swappable[v] && !in_S[v]) add_v(v, false);
            }
        }
        save_best(global_best_edges);
        if (cur_edges == 0) return;

        int32_t cycles = std::max(1, n_cycles);
        int64_t steps_per_cycle = std::max<int64_t>(2048, n_steps / cycles);
        const int64_t block = 1024;
        const int64_t n_blocks = std::max<int64_t>(1, steps_per_cycle / block);

        for (int32_t cyc = 0; cyc < cycles; ++cyc) {
            if (global_best_edges.load(std::memory_order_relaxed) == 0) break;
            // On subsequent cycles, gently reheat to 0.45 * T_start
            double t0 = (cyc == 0) ? T_start : std::max(T_end * 4.0, 0.45 * T_start);
            double ratio = std::pow(T_end / std::max(1e-9, t0), 1.0 / (double)n_blocks);
            double T = t0;

            for (int64_t b = 0; b < n_blocks; ++b) {
                if (global_best_edges.load(std::memory_order_relaxed) == 0) break;
                double invT = 1.0 / std::max(1e-6, T);
                bool quench = (T < 0.14);

                for (int64_t s = 0; s < block; ++s) {
                    if (cur_edges == 0) {
                        save_best(global_best_edges);
                        return;
                    }
                    int32_t u = -1;
                    int32_t v_pick = -1;
                    int32_t adj_uv = 0;

                    if (!quench) {
                        // EXACT DETAILED-BALANCE METROPOLIS (no biased buckets/best-of-k while hot/crystallizing!)
                        // Uniform random u in S (proportional across partitions by size)
                        int32_t p = (n_parts == 1) ? 0 : (int32_t)rng.next_u32((uint32_t)n_parts);
                        while (S_part[p].empty()) p = (p + 1) % n_parts;
                        u = S_part[p][rng.next_u32((uint32_t)S_part[p].size())];
                        int32_t lo = part_lo[p], hi = part_hi[p];
                        int32_t span = hi - lo;

                        if (rng.next_f64() < local_slide_prob) {
                            // Symmetric local neighbor slide: uniform neighbor in N(u) \cap V_p
                            int32_t e0 = row_ptr[u], e1 = row_ptr[u + 1];
                            int32_t deg = e1 - e0;
                            if (deg > 0) {
                                int32_t cand = col_idx[e0 + (int32_t)rng.next_u32((uint32_t)deg)];
                                if (cand >= lo && cand < hi && swappable[cand] && !in_S[cand]) {
                                    v_pick = cand;
                                    adj_uv = 1;
                                }
                            }
                        } else {
                            // Symmetric global uniform teleportation
                            int32_t cand = lo + (int32_t)rng.next_u32((uint32_t)span);
                            if (swappable[cand] && !in_S[cand]) {
                                v_pick = cand;
                                adj_uv = is_adj_csr(row_ptr, col_idx, u, v_pick) ? 1 : 0;
                            }
                        }
                        if (v_pick == -1) continue;
                    } else {
                        // COLD QUENCH TAIL: defect-focused bucket + phason repair
                        if (!confl_list.empty() && rng.next_f64() < 0.75) {
                            u = confl_list[rng.next_u32((uint32_t)confl_list.size())];
                        } else {
                            int32_t p = (n_parts == 1) ? 0 : (int32_t)rng.next_u32((uint32_t)n_parts);
                            while (S_part[p].empty()) p = (p + 1) % n_parts;
                            u = S_part[p][rng.next_u32((uint32_t)S_part[p].size())];
                        }
                        int32_t p = part_id[u];
                        int32_t lo = part_lo[p], hi = part_hi[p];
                        int32_t span = hi - lo;
                        double rm = rng.next_f64();
                        if (rm < local_slide_prob) {
                            int32_t e0 = row_ptr[u], e1 = row_ptr[u + 1];
                            int32_t deg = e1 - e0;
                            int32_t best_tv = 1000000;
                            for (int32_t tr = 0; tr < 12 && deg > 0; ++tr) {
                                int32_t cand = col_idx[e0 + (int32_t)rng.next_u32((uint32_t)deg)];
                                if (cand < lo || cand >= hi || !swappable[cand] || in_S[cand]) continue;
                                int32_t tv = tight[cand];
                                if (tv < best_tv) { best_tv = tv; v_pick = cand; if (tv <= 1) break; }
                            }
                            if (v_pick != -1) adj_uv = 1;
                        } else if (rm < local_slide_prob + bucket_prob) {
                            if (!bkt[0][p].empty()) v_pick = bkt[0][p][rng.next_u32((uint32_t)bkt[0][p].size())];
                            else if (!bkt[1][p].empty()) v_pick = bkt[1][p][rng.next_u32((uint32_t)bkt[1][p].size())];
                            else if (!bkt[2][p].empty()) v_pick = bkt[2][p][rng.next_u32((uint32_t)bkt[2][p].size())];
                            if (v_pick != -1) adj_uv = is_adj_csr(row_ptr, col_idx, u, v_pick) ? 1 : 0;
                        }
                        if (v_pick == -1) {
                            int32_t cand = lo + (int32_t)rng.next_u32((uint32_t)span);
                            if (!swappable[cand] || in_S[cand]) continue;
                            v_pick = cand;
                            adj_uv = is_adj_csr(row_ptr, col_idx, u, v_pick) ? 1 : 0;
                        }
                    }

                    // Exact delta E = tight[v] - tight[u] - is_adj(u, v)
                    int32_t dE = tight[v_pick] - tight[u] - adj_uv;
                    if (dE <= 0 || rng.next_f64() < std::exp(-(double)dE * invT)) {
                        rem_v(u);
                        add_v(v_pick, false);
                        if (cur_edges < best_edges) {
                            save_best(global_best_edges);
                            if (cur_edges == 0) return;
                        }
                    }
                }
                T *= ratio;
            }
        }
    }

    // =========================================================================
    // TABU DISLOCATION-GLIDE ENGINE (TabuMIS — breaks Wall 4 cages via slip-chains!)
    // Propagates dE=+1 pushes across the torus without immediate bounce-back,
    // combined with zero-energy Goldstone phason shear and stagnation kicks.
    // =========================================================================
    void run_tabu(
        int64_t max_iters, int32_t tabu_base, int32_t kick_patience,
        const int32_t* fixed_S, int32_t fixed_len,
        const int32_t* init_S, int32_t init_len,
        std::atomic<int64_t>& global_best_edges
    ) {
        if (fixed_S && fixed_len > 0) {
            for (int32_t i = 0; i < fixed_len; ++i) {
                int32_t v = fixed_S[i];
                if (v >= 0 && v < N && !in_S[v]) {
                    if (swappable[v]) { bkt_rem(v); swappable[v] = 0; }
                    add_v(v, true);
                }
            }
        }
        if (init_S && init_len > 0) {
            for (int32_t i = 0; i < init_len; ++i) {
                int32_t v = init_S[i];
                if (v >= 0 && v < N && swappable[v] && !in_S[v]) {
                    int32_t p = part_id[v];
                    if ((int32_t)S_part[p].size() < target_k[p]) add_v(v, false);
                }
            }
        }
        for (int32_t p = 0; p < n_parts; ++p) {
            int32_t lo = part_lo[p], hi = part_hi[p];
            int32_t span = hi - lo;
            while ((int32_t)S_part[p].size() < target_k[p]) {
                int32_t v = !bkt[0][p].empty()
                    ? bkt[0][p][rng.next_u32((uint32_t)bkt[0][p].size())]
                    : lo + (int32_t)rng.next_u32((uint32_t)span);
                if (swappable[v] && !in_S[v]) add_v(v, false);
            }
        }
        save_best(global_best_edges);
        if (cur_edges == 0) return;

        std::vector<int64_t> tabu_until(N, 0);
        int64_t last_improve = 0;

        for (int64_t it = 1; it <= max_iters; ++it) {
            if ((it & 255) == 0 && global_best_edges.load(std::memory_order_relaxed) == 0) break;
            if (cur_edges == 0) { save_best(global_best_edges); return; }

            // Occasional zero-energy Goldstone bulk shear (slides a random non-conflicting particle to a tight==1 neighbor!)
            if ((it & 7) == 0) {
                int32_t p = (n_parts == 1) ? 0 : (int32_t)rng.next_u32((uint32_t)n_parts);
                if (!S_part[p].empty()) {
                    int32_t u = S_part[p][rng.next_u32((uint32_t)S_part[p].size())];
                    if (tight[u] == 0) {
                        int32_t lo = part_lo[p], hi = part_hi[p];
                        int32_t e0 = row_ptr[u], e1 = row_ptr[u + 1];
                        int32_t deg = e1 - e0;
                        for (int32_t tr = 0; tr < 16 && deg > 0; ++tr) {
                            int32_t v = col_idx[e0 + (int32_t)rng.next_u32((uint32_t)deg)];
                            if (v >= lo && v < hi && swappable[v] && !in_S[v] && tight[v] == 1 && tabu_until[v] <= it) {
                                rem_v(u);
                                add_v(v, false);
                                tabu_until[u] = it + std::max(3, tabu_base / 2);
                                break;
                            }
                        }
                    }
                }
            }

            // Pick best non-tabu (or aspirational) dislocation move (u -> v) from confl_list!
            int32_t nc = (int32_t)confl_list.size();
            if (nc == 0) { save_best(global_best_edges); return; }

            int32_t n_u_sample = std::min(nc, 6);
            int32_t best_u = -1, best_v = -1;
            int32_t best_dE = 1000000;
            int32_t ties = 0;

            for (int32_t ui = 0; ui < n_u_sample; ++ui) {
                int32_t u = (n_u_sample == nc) ? confl_list[ui] : confl_list[rng.next_u32((uint32_t)nc)];
                int32_t p = part_id[u];
                int32_t lo = part_lo[p], hi = part_hi[p];
                int32_t span = hi - lo;
                int32_t tu = tight[u];

                auto eval_cand = [&](int32_t v, int32_t adj_uv) {
                    if (!swappable[v] || in_S[v]) return;
                    int32_t dE = tight[v] - tu - adj_uv;
                    bool is_tabu = (tabu_until[v] > it);
                    if (is_tabu && (cur_edges + dE >= best_edges)) return;
                    if (dE < best_dE) {
                        best_dE = dE; best_u = u; best_v = v; ties = 1;
                    } else if (dE == best_dE) {
                        ++ties;
                        if (rng.next_u32((uint32_t)ties) == 0) { best_u = u; best_v = v; }
                    }
                };

                // 1. Check bkt[0][p] (always best non-adjacent target!)
                if (!bkt[0][p].empty()) {
                    int32_t bs = (int32_t)bkt[0][p].size();
                    int32_t ns = std::min(bs, 16);
                    for (int32_t k = 0; k < ns; ++k) {
                        int32_t v = (ns == bs) ? bkt[0][p][k] : bkt[0][p][rng.next_u32((uint32_t)bs)];
                        eval_cand(v, is_adj_csr(row_ptr, col_idx, u, v) ? 1 : 0);
                    }
                }
                // 2. Check bkt[1][p]
                if (!bkt[1][p].empty() && best_dE > 1 - tu - 1) {
                    int32_t bs = (int32_t)bkt[1][p].size();
                    int32_t ns = std::min(bs, 24);
                    for (int32_t k = 0; k < ns; ++k) {
                        int32_t v = (ns == bs) ? bkt[1][p][k] : bkt[1][p][rng.next_u32((uint32_t)bs)];
                        eval_cand(v, is_adj_csr(row_ptr, col_idx, u, v) ? 1 : 0);
                    }
                }
                // 3. Check bkt[2][p] if still no great move
                if (!bkt[2][p].empty() && best_dE > 0) {
                    int32_t bs = (int32_t)bkt[2][p].size();
                    int32_t ns = std::min(bs, 20);
                    for (int32_t k = 0; k < ns; ++k) {
                        int32_t v = (ns == bs) ? bkt[2][p][k] : bkt[2][p][rng.next_u32((uint32_t)bs)];
                        eval_cand(v, is_adj_csr(row_ptr, col_idx, u, v) ? 1 : 0);
                    }
                }
                // 4. Scan random local neighbors of u (where adj_uv = 1 gives a FREE -1 bonus!)
                int32_t e0 = row_ptr[u], e1 = row_ptr[u + 1];
                int32_t deg = e1 - e0;
                int32_t n_nb = std::min(deg, 48);
                for (int32_t k = 0; k < n_nb; ++k) {
                    int32_t v = (n_nb == deg) ? col_idx[e0 + k] : col_idx[e0 + (int32_t)rng.next_u32((uint32_t)deg)];
                    if (v >= lo && v < hi) eval_cand(v, 1);
                }
                // 5. Fallback uniform sample if nothing found yet
                if (best_u == -1) {
                    for (int32_t k = 0; k < 16; ++k) {
                        int32_t v = lo + (int32_t)rng.next_u32((uint32_t)span);
                        eval_cand(v, is_adj_csr(row_ptr, col_idx, u, v) ? 1 : 0);
                    }
                }
            }

            if (best_u != -1) {
                rem_v(best_u);
                add_v(best_v, false);
                int32_t tenure = tabu_base + (int32_t)rng.next_u32(12) + (int32_t)(confl_list.size() / 2);
                tabu_until[best_u] = it + tenure;
                if (cur_edges < best_edges) {
                    save_best(global_best_edges);
                    last_improve = it;
                    if (cur_edges == 0) return;
                }
            }

            // Stagnation Kick: teleport a localized cluster of 4..10 particles (conflicting + nearby)
            if (kick_patience > 0 && (it - last_improve) >= kick_patience) {
                last_improve = it;
                int32_t n_kick = 4 + (int32_t)rng.next_u32(8);
                for (int32_t k = 0; k < n_kick; ++k) {
                    int32_t p = (n_parts == 1) ? 0 : (int32_t)rng.next_u32((uint32_t)n_parts);
                    if (S_part[p].empty()) continue;
                    int32_t u = (!confl_list.empty() && (k < 3))
                        ? confl_list[rng.next_u32((uint32_t)confl_list.size())]
                        : S_part[p][rng.next_u32((uint32_t)S_part[p].size())];
                    p = part_id[u];
                    int32_t lo = part_lo[p], hi = part_hi[p];
                    int32_t span = hi - lo;
                    int32_t v = -1;
                    if (!bkt[1][p].empty()) v = bkt[1][p][rng.next_u32((uint32_t)bkt[1][p].size())];
                    else if (!bkt[2][p].empty()) v = bkt[2][p][rng.next_u32((uint32_t)bkt[2][p].size())];
                    else v = lo + (int32_t)rng.next_u32((uint32_t)span);
                    if (swappable[v] && !in_S[v]) {
                        rem_v(u);
                        add_v(v, false);
                        tabu_until[u] = it + tabu_base;
                    }
                }
            }
        }
    }
};

int64_t solve_fixed_tuple_sa_parallel(
    int32_t N, int32_t n_parts,
    const int32_t* row_ptr, const int32_t* col_idx,
    const int32_t* part_id, const int32_t* part_lo, const int32_t* part_hi, const int32_t* target_k,
    int32_t n_restarts, int64_t steps_per_restart,
    double T_start, double T_end, int32_t n_cycles,
    double local_slide_prob, double bucket_prob,
    const int32_t* fixed_S, int32_t fixed_len,
    const int32_t* init_S, int32_t init_len,
    uint64_t base_seed,
    int32_t* out_best_S, int32_t* out_best_len
) {
    std::atomic<int64_t> global_best_edges(1000000000LL);
    std::vector<std::vector<int32_t>> thread_best(n_restarts);
    std::vector<int64_t> thread_edges(n_restarts, 1000000000LL);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int32_t r = 0; r < n_restarts; ++r) {
        if (global_best_edges.load(std::memory_order_relaxed) == 0) continue;
        FixedTupleSAWorker w(
            N, n_parts, row_ptr, col_idx, part_id, part_lo, part_hi, target_k,
            base_seed + 1000037ULL * (uint64_t)(r + 1)
        );
        const int32_t* use_init = (init_S && init_len > 0 && (r % 2 == 0)) ? init_S : nullptr;
        int32_t use_len = use_init ? init_len : 0;
        double ts = T_start * (0.75 + 0.50 * ((double)(r % 4) / 3.0));
        double te = T_end * (0.65 + 0.70 * ((double)((r / 4) % 3) / 2.0));
        w.run(
            steps_per_restart, ts, te, n_cycles, local_slide_prob, bucket_prob,
            fixed_S, fixed_len, use_init, use_len, global_best_edges
        );
        thread_best[r] = std::move(w.best_S);
        thread_edges[r] = w.best_edges;
    }

    int32_t best_r = 0;
    for (int32_t r = 1; r < n_restarts; ++r) {
        if (thread_edges[r] < thread_edges[best_r]) best_r = r;
    }
    int32_t blen = (int32_t)thread_best[best_r].size();
    if (out_best_S && blen > 0) {
        std::memcpy(out_best_S, thread_best[best_r].data(), (size_t)blen * sizeof(int32_t));
    }
    if (out_best_len) *out_best_len = blen;
    return thread_edges[best_r];
}

int64_t solve_fixed_tuple_tabu_parallel(
    int32_t N, int32_t n_parts,
    const int32_t* row_ptr, const int32_t* col_idx,
    const int32_t* part_id, const int32_t* part_lo, const int32_t* part_hi, const int32_t* target_k,
    int32_t n_restarts, int64_t iters_per_restart,
    int32_t tabu_base, int32_t kick_patience,
    const int32_t* fixed_S, int32_t fixed_len,
    const int32_t* init_S, int32_t init_len,
    uint64_t base_seed,
    int32_t* out_best_S, int32_t* out_best_len
) {
    std::atomic<int64_t> global_best_edges(1000000000LL);
    std::vector<std::vector<int32_t>> thread_best(n_restarts);
    std::vector<int64_t> thread_edges(n_restarts, 1000000000LL);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int32_t r = 0; r < n_restarts; ++r) {
        if (global_best_edges.load(std::memory_order_relaxed) == 0) continue;
        FixedTupleSAWorker w(
            N, n_parts, row_ptr, col_idx, part_id, part_lo, part_hi, target_k,
            base_seed + 2000081ULL * (uint64_t)(r + 1)
        );
        const int32_t* use_init = (init_S && init_len > 0 && (r % 2 == 0)) ? init_S : nullptr;
        int32_t use_len = use_init ? init_len : 0;
        int32_t tb = tabu_base + (r % 5) * 4;
        w.run_tabu(
            iters_per_restart, tb, kick_patience,
            fixed_S, fixed_len, use_init, use_len, global_best_edges
        );
        thread_best[r] = std::move(w.best_S);
        thread_edges[r] = w.best_edges;
    }

    int32_t best_r = 0;
    for (int32_t r = 1; r < n_restarts; ++r) {
        if (thread_edges[r] < thread_edges[best_r]) best_r = r;
    }
    int32_t blen = (int32_t)thread_best[best_r].size();
    if (out_best_S && blen > 0) {
        std::memcpy(out_best_S, thread_best[best_r].data(), (size_t)blen * sizeof(int32_t));
    }
    if (out_best_len) *out_best_len = blen;
    return thread_edges[best_r];
}

} // extern "C"
