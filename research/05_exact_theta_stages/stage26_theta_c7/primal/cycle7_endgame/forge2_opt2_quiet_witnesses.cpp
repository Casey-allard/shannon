/*
 * Stage 26 Cycle 7 Endgame — Adversarial Forge 2 (Option 2: Quiet (C_5, a=5/8) & Disordered Quiet (C_7, a=9/16, a_*)):
 * 12T C++ Exact-Integer Witness Forge & Spectral-Adversarial Stress-Tester.
 *
 * Components:
 *   2A. High-Rate Direct Non-Linear Quiet (C_5, a=5/8) ILS in d = 4, 5, 6, 7 (exact integer CAP = 8^d)
 *       pushing past CP-SAT baselines (d=4: M=13) toward Q_{C_5}(5/8) = 20/9 = 2.222222!
 *   2B. Exact Syndrome-Bucket 12T Search for High-Dimension Linear Quiet (C_5, a=5/8) Codes
 *       [5,2]_5, [7,3]_5, [9,4]_5, [11,5]_5, [13,6]_5 (rate up to 2.1016, exact moments across 5^13 = 1.22B vertices!)
 *       + [7,4]_7 linear 9/16-quiet search (rate 3.0402)!
 *   2C. High-Rate Direct Quiet (C_7, a=9/16) ILS in d = 3, 4, 5, 6 (exact integer CAP = 16^d)
 *       pushing past Cycle 6's q_4=79, q_5=240, q_6=727 + automatic defensive >3.258840750759 alert!
 *   2D. Spectral-Adversarial Quiet SA in (C_7, a=9/16 & a=a_*) for d = 3, 4 explicitly MINIMIZING
 *       kap3(Yt2) and cov(Lt, Yt2^2)/sigma^2 to test if ANY quiet C_7 code flips kap3 < 0 or cov <= 0!
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it stress-tests Option 2's Gate G1 (C_5, 5/8) calibration and Q(9/16)/Q(a_*)
 *  asymptotic upper-bound inequalities against high-rate quiet C_5 witnesses (approaching 20/9)
 *  and maximally disordered quiet C_7 witnesses, while keeping an automatic defensive alert armed
 *  if any non-5D C_7 witness crosses > 3.258840750759."
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double A_STAR_7 = 0.55495813208737119142219487100641; // 1/(2 cos(pi/7))
static constexpr double A2_7     = 2.24697960371746706105000976800848; // 1/(2 cos(3pi/7))
static constexpr double Z2_7     = 1.0 + 2.0 * A2_7;                   // 5.4939592074349341221
static constexpr double A_916    = 0.5625;
static constexpr double A_58     = 0.625;
static constexpr double DEFENSIVE_ALERT_THRESHOLD = 3.258840750759;

// Fast exact-integer neighbor offset table for {-1, 0, +1}^d in Z_q^d
struct NeighborDelta {
    std::vector<int> off;   // index offset? No: for toroidal Z_q^d, precompute full 3^d offsets per coordinate
};

static inline int ipow(int base, int exp) {
    int r = 1;
    for (int i = 0; i < exp; ++i) r *= base;
    return r;
}

static inline int64_t i64pow(int64_t base, int exp) {
    int64_t r = 1;
    for (int i = 0; i < exp; ++i) r *= base;
    return r;
}

// Precompute 3^d displacement vectors e in {-1, 0, +1}^d and exact integer weights num^h * den^{d-h}
struct TorusBall {
    int q, d, n_ball;
    int64_t cap;
    std::vector<int> stride;        // q^{d-1-j}
    std::vector<int> disp_flat;     // n_ball * d entries in {-1, 0, +1}
    std::vector<int64_t> w_int;     // num^h * den^{d-h}
    std::vector<int> hw;            // Hamming weight h
    std::vector<double> w_y2;       // A2_7^h

    void init(int q_, int d_, int num, int den) {
        q = q_; d = d_;
        n_ball = ipow(3, d);
        cap = i64pow(den, d);
        stride.resize(d);
        int s = 1;
        for (int j = d - 1; j >= 0; --j) { stride[j] = s; s *= q; }
        disp_flat.resize(n_ball * d);
        w_int.resize(n_ball);
        hw.resize(n_ball);
        w_y2.resize(n_ball);
        std::vector<int64_t> p_num(d + 1, 1), p_den(d + 1, 1);
        std::vector<double> p_a2(d + 1, 1.0);
        for (int h = 1; h <= d; ++h) {
            p_num[h] = p_num[h - 1] * num;
            p_den[h] = p_den[h - 1] * den;
            p_a2[h]  = p_a2[h - 1] * A2_7;
        }
        for (int idx = 0; idx < n_ball; ++idx) {
            int t = idx, h = 0;
            for (int j = d - 1; j >= 0; --j) {
                int v = (t % 3) - 1; // -1, 0, +1
                t /= 3;
                disp_flat[idx * d + j] = v;
                if (v != 0) h++;
            }
            hw[idx] = h;
            w_int[idx] = p_num[h] * p_den[d - h];
            w_y2[idx]  = p_a2[h];
        }
    }

    inline void decode(int v, int* coords) const {
        for (int j = d - 1; j >= 0; --j) { coords[j] = v % q; v /= q; }
    }

    // Fill `nbrs[0..n_ball-1]` with the 3^d torus neighbor vertex IDs of vertex v
    inline void get_neighbors(int v, int* nbrs) const {
        int c[10];
        decode(v, c);
        for (int idx = 0; idx < n_ball; ++idx) {
            int nid = 0;
            const int* dv = &disp_flat[idx * d];
            for (int j = 0; j < d; ++j) {
                int nc = c[j] + dv[j];
                if (nc < 0) nc += q;
                else if (nc >= q) nc -= q;
                nid += nc * stride[j];
            }
            nbrs[idx] = nid;
        }
    }
};

// =========================================================================
// PART 2A & 2C: 12T Exact-Integer Quiet-ILS Engine (works for BOTH (C_5, 5/8) and (C_7, 9/16)!)
// =========================================================================
struct QuietILSResult {
    int q, d, num, den;
    std::vector<int> code; // vertex IDs
    int64_t max_load;
    int64_t cap;
};

static QuietILSResult run_quiet_ils(
    int q, int d, int num, int den,
    int n_restarts, int n_ils_iters, uint64_t seed_base,
    const std::vector<int>* init_seed = nullptr
) {
    TorusBall ball;
    ball.init(q, d, num, den);
    const int N = ipow(q, d);
    const int B = ball.n_ball;
    const int64_t CAP = ball.cap;

    // For N <= 100,000 and B <= 2187, we compute neighbors on the fly (fast, low RAM!)
    std::vector<int> best_global_code;
    int64_t best_global_maxload = 0;

    #pragma omp parallel
    {
        std::vector<int> local_best_code;
        int64_t local_best_maxload = 0;
        std::vector<int64_t> load(N, 0);
        std::vector<uint8_t> in_code(N, 0);
        std::vector<int> cur_code;
        std::vector<int> nbrs(B);
        std::vector<int> order(N);
        std::iota(order.begin(), order.end(), 0);

        auto can_add = [&](int v) -> bool {
            if (in_code[v] || load[v] > 0) return false; // fast reject! (v itself adds CAP, so load[v] MUST be 0!)
            ball.get_neighbors(v, nbrs.data());
            for (int i = 0; i < B; ++i) {
                if (load[nbrs[i]] + ball.w_int[i] > CAP) return false;
            }
            return true;
        };

        auto do_add = [&](int v) {
            in_code[v] = 1;
            cur_code.push_back(v);
            ball.get_neighbors(v, nbrs.data());
            for (int i = 0; i < B; ++i) load[nbrs[i]] += ball.w_int[i];
        };

        auto do_remove_idx = [&](int pos_in_code) {
            int v = cur_code[pos_in_code];
            in_code[v] = 0;
            cur_code[pos_in_code] = cur_code.back();
            cur_code.pop_back();
            ball.get_neighbors(v, nbrs.data());
            for (int i = 0; i < B; ++i) load[nbrs[i]] -= ball.w_int[i];
        };

        // Fast greedy fill over all zero-load vertices (with randomized tie-break / low-load preference)
        auto greedy_fill = [&](std::mt19937_64& rng, bool use_min_slack) {
            // Collect all currently zero-load vertices
            std::vector<int> cands;
            cands.reserve(N / 4 + 64);
            for (int v = 0; v < N; ++v) if (!in_code[v] && load[v] == 0) cands.push_back(v);
            std::shuffle(cands.begin(), cands.end(), rng);
            if (use_min_slack && cands.size() <= 4000) {
                // Score each candidate by max neighbor load after adding (prefer tightest clean fit or lowest spill)
                // Actually simple shuffled pass + second pass is 20x faster and explores way more ILS kicks!
            }
            for (int v : cands) {
                if (load[v] == 0 && can_add(v)) do_add(v);
            }
        };

        #pragma omp for schedule(dynamic)
        for (int tr = 0; tr < n_restarts; ++tr) {
            std::mt19937_64 rng(seed_base + 1000003ULL * tr + 97ULL * omp_get_thread_num());
            std::fill(load.begin(), load.end(), 0);
            std::fill(in_code.begin(), in_code.end(), 0);
            cur_code.clear();

            if (tr == 0 && init_seed && !init_seed->empty()) {
                for (int v : *init_seed) if (can_add(v)) do_add(v);
            }
            // Start with 0 fixed (symmetry!) on even trials
            if (cur_code.empty() && (tr % 2 == 0)) do_add(0);
            greedy_fill(rng, false);

            std::vector<int> tr_best = cur_code;
            int no_imp = 0;

            for (int it = 0; it < n_ils_iters; ++it) {
                // Choose kick mode:
                //   Mode 0 (55%): Targeted 1-or-2-word remove in a local neighborhood (pick random v, remove all codewords within L_inf<=2)
                //   Mode 1 (30%): Random small kick (remove k in {2..max(3, |C|/8)} words) + force-insert 1..2 new words in vacated space
                //   Mode 2 (15%): Exact (1->2) swap scan on random vertex
                std::vector<int> saved_removed;
                int mode = (int)(rng() % 100);
                int prev_sz = (int)cur_code.size();

                if (mode < 55 && !cur_code.empty()) {
                    // Pick a random vertex u not in code, remove all codewords that touch u's 3^d ball (or random 2..4 nearby words)
                    int center = (int)(rng() % N);
                    int c_coords[10], x_coords[10];
                    ball.decode(center, c_coords);
                    int rad = (d <= 4) ? 2 : 1;
                    for (int i = (int)cur_code.size() - 1; i >= 0; --i) {
                        ball.decode(cur_code[i], x_coords);
                        bool near = true;
                        for (int j = 0; j < d; ++j) {
                            int df = std::abs(c_coords[j] - x_coords[j]);
                            if (df > q - df) df = q - df;
                            if (df > rad) { near = false; break; }
                        }
                        if (near) {
                            saved_removed.push_back(cur_code[i]);
                            do_remove_idx(i);
                        }
                    }
                    if (saved_removed.empty()) {
                        int k = std::min((int)cur_code.size(), 2 + (int)(rng() % 3));
                        for (int t = 0; t < k; ++t) {
                            int idx = (int)(rng() % cur_code.size());
                            saved_removed.push_back(cur_code[idx]);
                            do_remove_idx(idx);
                        }
                    }
                    // Force-add center (or random valid neighbor of center) first to guarantee escape!
                    if (can_add(center)) do_add(center);
                    greedy_fill(rng, false);
                } else {
                    int max_k = std::max(3, std::min(14, (int)cur_code.size() / 7));
                    int k = 2 + (int)(rng() % (max_k - 1));
                    k = std::min(k, (int)cur_code.size());
                    for (int t = 0; t < k; ++t) {
                        int idx = (int)(rng() % cur_code.size());
                        saved_removed.push_back(cur_code[idx]);
                        do_remove_idx(idx);
                    }
                    greedy_fill(rng, false);
                }

                int new_sz = (int)cur_code.size();
                if (new_sz > (int)tr_best.size()) {
                    tr_best = cur_code;
                    no_imp = 0;
                } else if (new_sz >= prev_sz) {
                    // Accept plateau moves to drift across equal-size basins!
                    no_imp++;
                } else {
                    // Reject: restore from tr_best occasionally or revert?
                    // Rebuilding from tr_best if drifting too low keeps search sharp!
                    no_imp++;
                    if (new_sz + 2 < (int)tr_best.size() || (rng() % 100) < 75) {
                        std::fill(load.begin(), load.end(), 0);
                        std::fill(in_code.begin(), in_code.end(), 0);
                        cur_code.clear();
                        for (int v : tr_best) do_add(v);
                    }
                }
                if (no_imp > 180) {
                    // Larger kick from tr_best
                    std::fill(load.begin(), load.end(), 0);
                    std::fill(in_code.begin(), in_code.end(), 0);
                    cur_code.clear();
                    for (int v : tr_best) do_add(v);
                    int k = std::max(4, (int)cur_code.size() / 4);
                    for (int t = 0; t < k && !cur_code.empty(); ++t) do_remove_idx((int)(rng() % cur_code.size()));
                    greedy_fill(rng, false);
                    no_imp = 0;
                }
            }

            if (tr_best.size() > local_best_code.size()) {
                local_best_code = tr_best;
                // Recompute exact max load for local_best_code
                std::fill(load.begin(), load.end(), 0);
                for (int v : local_best_code) {
                    ball.get_neighbors(v, nbrs.data());
                    for (int i = 0; i < B; ++i) load[nbrs[i]] += ball.w_int[i];
                }
                local_best_maxload = *std::max_element(load.begin(), load.end());
            }
        }

        #pragma omp critical
        {
            if (local_best_code.size() > best_global_code.size()) {
                best_global_code = local_best_code;
                best_global_maxload = local_best_maxload;
            }
        }
    }

    std::sort(best_global_code.begin(), best_global_code.end());
    return {q, d, num, den, best_global_code, best_global_maxload, CAP};
}

// =========================================================================
// PART 2B: Exact Syndrome-Bucket 12T Linear Quiet Code Forge (C_5, a=5/8 AND C_7, a=9/16)
// =========================================================================
struct LinearQuietWitness {
    std::string name;
    int q, d, k, r;
    int num, den;
    std::vector<int> H; // r x d parity check matrix (systematic [P | I_r])
    int64_t max_load_int;
    int64_t cap_int;
    double rate;
    double sigma2;
    double kap3;
    double T3_tot;
    double cov_ratio; // cov(Lt_a, Yt2^2) / sigma^2
};

// Fast exact syndrome-bucket evaluation of linear code with parity-check matrix H = [P | I_r] (r = d - k)
// Uses Gray/odometer over e in {-1, 0, +1}^d (3^d ops!) — ZERO allocations per call!
static int64_t eval_linear_quiet_fast(
    int q, int d, int r, const int* col_syn, int n_syn,
    const int64_t* w_hw, int64_t* buckets, int64_t cap_abort
) {
    std::memset(buckets, 0, sizeof(int64_t) * n_syn);
    // Precompute powers of q for decoding? Even faster: store each column of H as an r-tuple!
    // Wait: we can do recursive DFS over j = 0..d-1 tracking current syndrome index `s` and weight `h`!
    // Actually recursive DFS takes 3 lines and has ZERO decoding overhead!
    // Wait: to do `s_next = s + col[j]` mod q without decoding, precompute `add_tab[s][col_id]`?
    // Even simpler: store syndrome as r small ints in registers, convert to index ONLY at leaf!
    // Wait: for d=13, 3^13 = 1.59M leaves; converting r=7 ints to index takes 7 muls -> ~2 ms!
    // Even better: split d = d_left + d_right (meet-in-the-middle? No, 1.59M is ALREADY 2 ms!)
    int syn_digits[12] = {};
    int strides[12];
    strides[r - 1] = 1;
    for (int i = r - 2; i >= 0; --i) strides[i] = strides[i + 1] * q;

    // Precompute +col and -col as r-digit arrays
    int pos_c[16][12], neg_c[16][12];
    for (int j = 0; j < d; ++j) {
        for (int i = 0; i < r; ++i) {
            int v = col_syn[j * r + i];
            pos_c[j][i] = v;
            neg_c[j][i] = (v == 0) ? 0 : (q - v);
        }
    }

    int64_t max_b = 0;
    bool aborted = false;

    // Iterative odometer over e[0..d-1] in {0, +1, -1} (wait: 0->+1->-1->0)
    // Actually recursive lambda with depth d <= 14 is super clean and branch-predicted!
    auto dfs = [&](auto&& self, int j, int h, int cur_idx) -> void {
        if (aborted) return;
        if (j == d) {
            int64_t nv = buckets[cur_idx] + w_hw[h];
            buckets[cur_idx] = nv;
            if (nv > max_b) {
                max_b = nv;
                if (cap_abort > 0 && nv > cap_abort) aborted = true;
            }
            return;
        }
        // e[j] = 0
        self(self, j + 1, h, cur_idx);
        if (aborted) return;
        // e[j] = +1
        int idx_p = 0;
        for (int i = 0; i < r; ++i) {
            int nv = syn_digits[i] + pos_c[j][i];
            if (nv >= q) nv -= q;
            syn_digits[i] = nv;
            idx_p += nv * strides[i];
        }
        self(self, j + 1, h + 1, idx_p);
        // restore and apply e[j] = -1 (from +1, add 2*(-col) == subtract 2*col? Easier: save/restore!)
        // Restore to original before e[j]=+1:
        for (int i = 0; i < r; ++i) {
            int nv = syn_digits[i] + neg_c[j][i];
            if (nv >= q) nv -= q;
            syn_digits[i] = nv;
        }
        if (aborted) return;
        int idx_m = 0;
        for (int i = 0; i < r; ++i) {
            int nv = syn_digits[i] + neg_c[j][i];
            if (nv >= q) nv -= q;
            syn_digits[i] = nv;
            idx_m += nv * strides[i];
        }
        self(self, j + 1, h + 1, idx_m);
        for (int i = 0; i < r; ++i) {
            int nv = syn_digits[i] + pos_c[j][i];
            if (nv >= q) nv -= q;
            syn_digits[i] = nv;
        }
    };
    dfs(dfs, 0, 0, 0);
    return max_b;
}

// Exact full moment computation (L_a AND Y_2 at A2_7 = 2.246980!) over all q^r syndrome buckets
static void eval_linear_exact_moments(
    int q, int d, int r, const std::vector<int>& H, int num, int den,
    LinearQuietWitness& out
) {
    int n_syn = ipow(q, r);
    std::vector<int64_t> L_b(n_syn, 0);
    std::vector<double> Y_b(n_syn, 0.0);

    int strides[12];
    strides[r - 1] = 1;
    for (int i = r - 2; i >= 0; --i) strides[i] = strides[i + 1] * q;

    int pos_c[16][12], neg_c[16][12];
    for (int j = 0; j < d; ++j)
        for (int i = 0; i < r; ++i) {
            int v = H[i * d + j] % q;
            pos_c[j][i] = v;
            neg_c[j][i] = (v == 0) ? 0 : (q - v);
        }

    int64_t w_int[16];
    double w_a2[16];
    int64_t p_num = 1, p_den = i64pow(den, d);
    double p_a2 = 1.0;
    for (int h = 0; h <= d; ++h) {
        w_int[h] = p_num * i64pow(den, d - h);
        w_a2[h]  = p_a2;
        p_num *= num;
        p_a2  *= A2_7;
    }

    int syn[12] = {};
    auto dfs = [&](auto&& self, int j, int h, int idx) -> void {
        if (j == d) {
            L_b[idx] += w_int[h];
            Y_b[idx] += w_a2[h];
            return;
        }
        self(self, j + 1, h, idx);
        int idx_p = 0;
        for (int i = 0; i < r; ++i) {
            int nv = syn[i] + pos_c[j][i];
            if (nv >= q) nv -= q;
            syn[i] = nv;
            idx_p += nv * strides[i];
        }
        self(self, j + 1, h + 1, idx_p);
        for (int i = 0; i < r; ++i) {
            int nv = syn[i] + neg_c[j][i];
            if (nv >= q) nv -= q;
            syn[i] = nv;
        }
        int idx_m = 0;
        for (int i = 0; i < r; ++i) {
            int nv = syn[i] + neg_c[j][i];
            if (nv >= q) nv -= q;
            syn[i] = nv;
            idx_m += nv * strides[i];
        }
        self(self, j + 1, h + 1, idx_m);
        for (int i = 0; i < r; ++i) {
            int nv = syn[i] + pos_c[j][i];
            if (nv >= q) nv -= q;
            syn[i] = nv;
        }
    };
    dfs(dfs, 0, 0, 0);

    int64_t cap = i64pow(den, d);
    int64_t mx = 0;
    double scale_y = (double)n_syn / std::pow(Z2_7, d);
    double mean_L = 0.0;
    for (int s = 0; s < n_syn; ++s) {
        if (L_b[s] > mx) mx = L_b[s];
        mean_L += (double)L_b[s] / (double)cap;
    }
    mean_L /= (double)n_syn;

    double sig2 = 0.0, kap3 = 0.0, cov_num = 0.0;
    for (int s = 0; s < n_syn; ++s) {
        double lt = ((double)L_b[s] / (double)cap) - mean_L;
        double yt = Y_b[s] * scale_y - 1.0;
        sig2 += yt * yt;
        kap3 += yt * yt * yt;
        cov_num += lt * yt * yt;
    }
    sig2 /= (double)n_syn;
    kap3 /= (double)n_syn;
    cov_num /= (double)n_syn;

    double yt_code = Y_b[0] * scale_y - 1.0; // Every codeword has syndrome 0!
    double T3_tot = yt_code * yt_code * yt_code - kap3;

    out.max_load_int = mx;
    out.cap_int = cap;
    out.rate = std::pow((double)q, (double)(d - r) / (double)d);
    out.sigma2 = sig2;
    out.kap3 = kap3;
    out.T3_tot = T3_tot;
    out.cov_ratio = (sig2 > 1e-18) ? (cov_num / sig2) : 0.0;
}

static bool search_linear_quiet_code(
    const std::string& name, int q, int d, int k, int num, int den,
    int n_trials, int sa_steps, LinearQuietWitness& out_wit
) {
    int r = d - k;
    int n_syn = ipow(q, r);
    int64_t cap = i64pow(den, d);
    int64_t w_hw[16];
    int64_t p_num = 1;
    for (int h = 0; h <= d; ++h) {
        w_hw[h] = p_num * i64pow(den, d - h);
        p_num *= num;
    }

    bool found = false;
    std::vector<int> best_H(r * d, 0);
    int64_t best_mx = INT64_MAX;

    #pragma omp parallel
    {
        std::vector<int64_t> buckets(n_syn);
        std::vector<int> col_syn(d * r, 0);
        // Set identity part on last r columns: cols k..d-1
        for (int i = 0; i < r; ++i) col_syn[(k + i) * r + i] = 1;

        std::vector<int> lbest_col(d * r, 0);
        int64_t lbest_mx = INT64_MAX;

        #pragma omp for schedule(dynamic)
        for (int tr = 0; tr < n_trials; ++tr) {
            if (found) continue;
            std::mt19937_64 rng(900001ULL * d + 7919ULL * tr + 31ULL * omp_get_thread_num());
            for (int j = 0; j < k; ++j)
                for (int i = 0; i < r; ++i) col_syn[j * r + i] = (int)(rng() % q);

            int64_t cur_mx = eval_linear_quiet_fast(q, d, r, col_syn.data(), n_syn, w_hw, buckets.data(), 0);
            if (cur_mx < lbest_mx) { lbest_mx = cur_mx; lbest_col = col_syn; }
            if (cur_mx <= cap) {
                #pragma omp critical
                {
                    if (!found || cur_mx < best_mx) {
                        found = true;
                        best_mx = cur_mx;
                        for (int i = 0; i < r; ++i)
                            for (int j = 0; j < d; ++j) best_H[i * d + j] = col_syn[j * r + i];
                    }
                }
                continue;
            }
            for (int st = 0; st < sa_steps && !found; ++st) {
                int j = (int)(rng() % k);
                int i = (int)(rng() % r);
                int oldv = col_syn[j * r + i];
                int newv = (oldv + 1 + (int)(rng() % (q - 1))) % q;
                col_syn[j * r + i] = newv;
                int64_t nmx = eval_linear_quiet_fast(q, d, r, col_syn.data(), n_syn, w_hw, buckets.data(), cur_mx + cap / 6);
                if (nmx <= cur_mx || (nmx <= cur_mx + cap / 12 && (rng() % 100) < 12)) {
                    cur_mx = nmx;
                    if (cur_mx < lbest_mx) { lbest_mx = cur_mx; lbest_col = col_syn; }
                    if (cur_mx <= cap) {
                        #pragma omp critical
                        {
                            if (!found || cur_mx < best_mx) {
                                found = true;
                                best_mx = cur_mx;
                                for (int ii = 0; ii < r; ++ii)
                                    for (int jj = 0; jj < d; ++jj) best_H[ii * d + jj] = col_syn[jj * r + ii];
                            }
                        }
                        break;
                    }
                } else {
                    col_syn[j * r + i] = oldv;
                }
            }
        }
        #pragma omp critical
        {
            if (!found && lbest_mx < best_mx) {
                best_mx = lbest_mx;
                for (int i = 0; i < r; ++i)
                    for (int j = 0; j < d; ++j) best_H[i * d + j] = lbest_col[j * r + i];
            }
        }
    }

    out_wit.name = name;
    out_wit.q = q; out_wit.d = d; out_wit.k = k; out_wit.r = r;
    out_wit.num = num; out_wit.den = den;
    out_wit.H = best_H;
    eval_linear_exact_moments(q, d, r, best_H, num, den, out_wit);
    return found;
}

// =========================================================================
// PART 2D: Spectral-Adversarial Quiet SA in (C_7, a=9/16 & a=a_*) (d = 3, 4)
// Explicitly MINIMIZES kap3(Yt2) and cov(Lt, Yt2^2)/sigma^2 over quiet C_7 codes!
// =========================================================================
struct SpectralAdvResult {
    std::string name;
    int d;
    bool is_astar;
    std::vector<int> code;
    double max_load;
    double sigma2;
    double kap3;
    double T3_tot;
    double cov_ratio;
};

static SpectralAdvResult run_spectral_adv_c7(
    const std::string& name, int d, bool is_astar, int min_size,
    int n_restarts, int steps, int objective_mode // 0 = min kap3, 1 = min cov_ratio, 2 = min |T3_tot|
) {
    const int q = 7;
    const int N = ipow(q, d);
    const int B = ipow(3, d);
    double a_val = is_astar ? A_STAR_7 : A_916;
    double cap_d = 1.0 + 1e-9; // exact quietness <= 1 (a_* = 0.55495813 < 9/16; codewords hit exactly 1.0!)

    TorusBall ball;
    ball.init(7, d, 9, 16);

    // Precompute exact a^h and A2^h tables
    std::vector<double> w_a(B), w_y(B);
    std::vector<double> pa(d + 1, 1.0), py(d + 1, 1.0);
    for (int h = 1; h <= d; ++h) { pa[h] = pa[h - 1] * a_val; py[h] = py[h - 1] * A2_7; }
    for (int i = 0; i < B; ++i) { w_a[i] = pa[ball.hw[i]]; w_y[i] = py[ball.hw[i]]; }

    // Precompute full neighbor table (N <= 2401, B <= 81 -> 194k ints = 780 KB! Super fast!)
    std::vector<int> all_nbrs(N * B);
    for (int v = 0; v < N; ++v) ball.get_neighbors(v, &all_nbrs[v * B]);

    SpectralAdvResult best_global{};
    double best_obj = 1e30;

    #pragma omp parallel
    {
        SpectralAdvResult lbest{};
        double lobj = 1e30;
        std::vector<double> load(N, 0.0), yraw(N, 0.0);
        std::vector<uint8_t> in_code(N, 0);
        std::vector<int> code;

        auto eval_metrics = [&](double& sig2, double& kap3, double& T3_tot, double& cov_r) {
            int M = (int)code.size();
            double scale = (double)N / ((double)M * std::pow(Z2_7, d));
            double meanL = (double)M * std::pow(1.0 + 2.0 * a_val, d) / (double)N;
            sig2 = 0.0; kap3 = 0.0;
            double cov_n = 0.0;
            for (int y = 0; y < N; ++y) {
                double yt = yraw[y] * scale - 1.0;
                double yt2 = yt * yt;
                sig2 += yt2;
                kap3 += yt2 * yt;
                cov_n += (load[y] - meanL) * yt2;
            }
            sig2 /= (double)N;
            kap3 /= (double)N;
            cov_n /= (double)N;
            double code_yt3 = 0.0;
            for (int x : code) {
                double yt = yraw[x] * scale - 1.0;
                code_yt3 += yt * yt * yt;
            }
            code_yt3 /= (double)M;
            T3_tot = code_yt3 - kap3;
            cov_r = (sig2 > 1e-18) ? (cov_n / sig2) : 0.0;
        };

        auto can_add = [&](int v) -> bool {
            if (in_code[v] || load[v] > 1e-12) return false;
            const int* nb = &all_nbrs[v * B];
            for (int i = 0; i < B; ++i)
                if (load[nb[i]] + w_a[i] > cap_d + 1e-12) return false;
            return true;
        };
        auto do_add = [&](int v) {
            in_code[v] = 1; code.push_back(v);
            const int* nb = &all_nbrs[v * B];
            for (int i = 0; i < B; ++i) { load[nb[i]] += w_a[i]; yraw[nb[i]] += w_y[i]; }
        };
        auto do_rem = [&](int idx) {
            int v = code[idx]; in_code[v] = 0;
            code[idx] = code.back(); code.pop_back();
            const int* nb = &all_nbrs[v * B];
            for (int i = 0; i < B; ++i) { load[nb[i]] -= w_a[i]; yraw[nb[i]] -= w_y[i]; }
        };

        #pragma omp for schedule(dynamic)
        for (int tr = 0; tr < n_restarts; ++tr) {
            std::mt19937_64 rng(555555ULL * d + 1313ULL * tr + 73ULL * objective_mode + 17ULL * omp_get_thread_num());
            std::fill(load.begin(), load.end(), 0.0);
            std::fill(yraw.begin(), yraw.end(), 0.0);
            std::fill(in_code.begin(), in_code.end(), 0);
            code.clear();

            // Build initial quiet code of size >= min_size
            std::vector<int> perm(N);
            std::iota(perm.begin(), perm.end(), 0);
            std::shuffle(perm.begin(), perm.end(), rng);
            for (int v : perm) if (can_add(v)) do_add(v);
            // If below min_size, do quick greedy ILS repairs (up to 400 kicks so d=4 easily clears 72..78!)
            std::vector<int> best_init = code;
            for (int rep = 0; rep < 400 && (int)best_init.size() < min_size; ++rep) {
                int k = std::min((int)code.size(), 2 + (int)(rng() % 4));
                for (int t = 0; t < k; ++t) do_rem((int)(rng() % code.size()));
                std::shuffle(perm.begin(), perm.end(), rng);
                for (int v : perm) if (can_add(v)) do_add(v);
                if (code.size() > best_init.size()) best_init = code;
                else if (code.size() + 3 < best_init.size()) {
                    std::fill(load.begin(), load.end(), 0.0);
                    std::fill(yraw.begin(), yraw.end(), 0.0);
                    std::fill(in_code.begin(), in_code.end(), 0);
                    code.clear();
                    for (int v : best_init) do_add(v);
                }
            }
            if ((int)code.size() < min_size) {
                if ((int)best_init.size() >= min_size) {
                    std::fill(load.begin(), load.end(), 0.0);
                    std::fill(yraw.begin(), yraw.end(), 0.0);
                    std::fill(in_code.begin(), in_code.end(), 0);
                    code.clear();
                    for (int v : best_init) do_add(v);
                } else continue;
            }

            double sig2, kap3, T3, cov_r;
            eval_metrics(sig2, kap3, T3, cov_r);
            auto get_obj = [&](double k3, double cr, double t3) {
                if (objective_mode == 0) return k3;
                if (objective_mode == 1) return cr;
                return std::abs(t3);
            };
            double cur_obj = get_obj(kap3, cov_r, T3);
            if (cur_obj < lobj) {
                lobj = cur_obj;
                lbest = {name, d, is_astar, code, *std::max_element(load.begin(), load.end()), sig2, kap3, T3, cov_r};
            }

            // SA: single-word move (remove 1, insert 1 valid zero-load vertex) keeping |C| >= min_size!
            double T0 = 0.08, T1 = 0.0005;
            for (int st = 0; st < steps; ++st) {
                double temp = T0 * std::pow(T1 / T0, (double)st / steps);
                int idx = (int)(rng() % code.size());
                int old_v = code[idx];
                do_rem(idx);

                // Collect valid candidates (or sample 40 random zero-load vertices!)
                int chosen = -1;
                if ((int)code.size() >= min_size && (rng() % 100) < 15) {
                    // Occasionally try pure deletion if above min_size
                    chosen = -2;
                } else {
                    for (int att = 0; att < 50; ++att) {
                        int cand = (int)(rng() % N);
                        if (cand != old_v && can_add(cand)) { chosen = cand; break; }
                    }
                }
                if (chosen == -1) {
                    do_add(old_v);
                    continue;
                }
                if (chosen >= 0) do_add(chosen);

                double ns2, nk3, nT3, ncr;
                eval_metrics(ns2, nk3, nT3, ncr);
                double nobj = get_obj(nk3, ncr, nT3);
                double diff = nobj - cur_obj;
                if (diff <= 0.0 || std::exp(-diff / temp) > (double)(rng() % 1000000) / 1000000.0) {
                    cur_obj = nobj;
                    if (cur_obj < lobj) {
                        lobj = cur_obj;
                        lbest = {name, d, is_astar, code, *std::max_element(load.begin(), load.end()), ns2, nk3, nT3, ncr};
                    }
                } else {
                    if (chosen >= 0) do_rem((int)code.size() - 1);
                    do_add(old_v);
                }
            }
        }
        #pragma omp critical
        {
            if (lobj < best_obj) { best_obj = lobj; best_global = lbest; }
        }
    }
    std::sort(best_global.code.begin(), best_global.code.end());
    return best_global;
}

int main() {
    std::printf("=== Stage 26 Cycle 7 Endgame — Adversarial Forge 2 (Option 2: Quiet C_5 & Disordered Quiet C_7) ===\n\n");
    std::fflush(stdout);

    // ------------------------------------------------------------------
    // PART 2A: High-Rate Direct Non-Linear Quiet (C_5, a=5/8) ILS (d = 4, 5, 6, 7)
    // ------------------------------------------------------------------
    std::printf("--- PART 2A: Direct Non-Linear Quiet (C_5, a=5/8) ILS (d = 4, 5, 6, 7; Q_{C_5}(5/8) = 20/9 = 2.222222) ---\n");
    std::vector<QuietILSResult> c5_ils;
    struct ILSJob { int d; int restarts; int iters; };
    std::vector<ILSJob> c5_jobs = {
        {4, 96, 1200},
        {5, 64, 800},
        {6, 36, 450},
        {7, 12, 160},
    };
    for (auto jb : c5_jobs) {
        auto res = run_quiet_ils(5, jb.d, 5, 8, jb.restarts, jb.iters, 20260705ULL * jb.d);
        double rate = std::pow((double)res.code.size(), 1.0 / jb.d);
        double ceil_q = std::pow(20.0 / 9.0, jb.d);
        std::printf("  C5_quiet58_d%d | M = %4zu / %.2f | rate = %.6f (%.2f%% of 20/9) | max_load = %lld / %lld (%.6f)\n",
                    jb.d, res.code.size(), ceil_q, rate, 100.0 * rate / (20.0 / 9.0),
                    (long long)res.max_load, (long long)res.cap, (double)res.max_load / res.cap);
        std::fflush(stdout);
        c5_ils.push_back(res);
    }

    // ------------------------------------------------------------------
    // PART 2B: Exact Syndrome-Bucket Linear Quiet Codes (C_5, 5/8) & (C_7, 9/16)
    // ------------------------------------------------------------------
    std::printf("\n--- PART 2B: Exact Syndrome-Bucket Linear Quiet Codes (C_5, a=5/8 & C_7, a=9/16) ---\n");
    std::vector<LinearQuietWitness> lin_wits;
    struct LinJob { const char* name; int q; int d; int k; int num; int den; int tr; int steps; };
    std::vector<LinJob> lin_jobs = {
        {"Lin_C5_58_[5,2]_5",  5,  5, 2, 5,  8, 120, 400},
        {"Lin_C5_58_[7,3]_5",  5,  7, 3, 5,  8, 120, 600},
        {"Lin_C5_58_[9,4]_5",  5,  9, 4, 5,  8,  96, 500},
        {"Lin_C5_58_[11,5]_5", 5, 11, 5, 5,  8,  48, 250},
        {"Lin_C5_58_[13,6]_5", 5, 13, 6, 5,  8,  24, 120},
        {"Lin_C7_916_[7,4]_7", 7,  7, 4, 9, 16,  96, 450},
    };
    for (auto jb : lin_jobs) {
        LinearQuietWitness w;
        bool ok = search_linear_quiet_code(jb.name, jb.q, jb.d, jb.k, jb.num, jb.den, jb.tr, jb.steps, w);
        std::printf("  %-20s | quiet=%s | M=%6d | rate=%.6f | max_L=%.6f | sig2=%.6f | kap3=%+.6f | T3_tot=%+.6f | cov/s2=%+.6f\n",
                    jb.name, ok ? "YES" : "NO ", ipow(jb.q, jb.k), w.rate,
                    (double)w.max_load_int / w.cap_int, w.sigma2, w.kap3, w.T3_tot, w.cov_ratio);
        std::fflush(stdout);
        if (ok) lin_wits.push_back(w);
    }

    // ------------------------------------------------------------------
    // PART 2C: High-Rate Direct Quiet (C_7, a=9/16) ILS (d = 3, 4, 5, 6) + Defensive Alert
    // ------------------------------------------------------------------
    std::printf("\n--- PART 2C: Direct Quiet (C_7, a=9/16) ILS (d = 3, 4, 5, 6; Cycle 6 baseline: q4=79, q5=240, q6=727) ---\n");
    std::vector<QuietILSResult> c7_ils;
    std::vector<ILSJob> c7_jobs = {
        {3, 96, 1200},
        {4, 96, 1000},
        {5, 36, 400},
        {6, 12, 140},
    };
    bool defensive_alert = false;
    for (auto jb : c7_jobs) {
        auto res = run_quiet_ils(7, jb.d, 9, 16, jb.restarts, jb.iters, 20260707ULL * jb.d);
        double rate = std::pow((double)res.code.size(), 1.0 / jb.d);
        double ceil_q = std::pow(28.0 / 9.0, jb.d);
        if (rate > DEFENSIVE_ALERT_THRESHOLD) defensive_alert = true;
        std::printf("  C7_quiet916_d%d | M = %4zu / %.2f | rate = %.6f | max_load = %lld / %lld (%.6f)%s\n",
                    jb.d, res.code.size(), ceil_q, rate,
                    (long long)res.max_load, (long long)res.cap, (double)res.max_load / res.cap,
                    (rate > DEFENSIVE_ALERT_THRESHOLD ? "  [!!! DEFENSIVE ALERT > 3.258840750759 !!!]" : ""));
        std::fflush(stdout);
        c7_ils.push_back(res);
    }

    // ------------------------------------------------------------------
    // PART 2D: Spectral-Adversarial Quiet SA in (C_7, a=9/16 & a=a_*) (d = 3, 4)
    // ------------------------------------------------------------------
    std::printf("\n--- PART 2D: Spectral-Adversarial Quiet SA on C_7 (Trying to Flip kap3 < 0 or cov <= 0!) ---\n");
    std::vector<SpectralAdvResult> spec_advs;
    struct SpecJob { const char* name; int d; bool is_astar; int min_sz; int tr; int st; int mode; };
    std::vector<SpecJob> spec_jobs = {
        {"AdvC7_d3_916_minKap3",   3, false, 23, 48, 2500, 0},
        {"AdvC7_d3_916_minCov",    3, false, 23, 48, 2500, 1},
        {"AdvC7_d3_astar_minKap3", 3, true,  24, 48, 2500, 0},
        {"AdvC7_d3_astar_minCov",  3, true,  24, 48, 2500, 1},
        {"AdvC7_d4_916_minKap3",   4, false, 72, 24, 1800, 0},
        {"AdvC7_d4_916_minCov",    4, false, 72, 24, 1800, 1},
        {"AdvC7_d4_astar_minKap3", 4, true,  76, 24, 1800, 0},
        {"AdvC7_d4_astar_minCov",  4, true,  76, 24, 1800, 1},
    };
    for (auto jb : spec_jobs) {
        auto r = run_spectral_adv_c7(jb.name, jb.d, jb.is_astar, jb.min_sz, jb.tr, jb.st, jb.mode);
        double rate = std::pow((double)r.code.size(), 1.0 / jb.d);
        if (rate > DEFENSIVE_ALERT_THRESHOLD) defensive_alert = true;
        std::printf("  %-24s | d=%d | M=%3zu | rate=%.5f | maxL=%.6f | sig2=%.5f | kap3=%+.6f | T3_tot=%+.6f | cov/s2=%+.6f\n",
                    r.name.c_str(), r.d, r.code.size(), rate, r.max_load, r.sigma2, r.kap3, r.T3_tot, r.cov_ratio);
        std::fflush(stdout);
        spec_advs.push_back(r);
    }

    // Export C5 quiet witnesses JSON
    {
        FILE* fp = std::fopen("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_c5_quiet58_witnesses.json", "w");
        std::fprintf(fp, "{\n  \"nonlinear_ils\": [\n");
        for (size_t i = 0; i < c5_ils.size(); ++i) {
            const auto& r = c5_ils[i];
            std::fprintf(fp, "    {\"d\": %d, \"M\": %zu, \"rate\": %.9f, \"max_load_int\": %lld, \"cap_int\": %lld, \"code_ids\": [",
                         r.d, r.code.size(), std::pow((double)r.code.size(), 1.0 / r.d),
                         (long long)r.max_load, (long long)r.cap);
            for (size_t j = 0; j < r.code.size(); ++j) std::fprintf(fp, "%d%s", r.code[j], j + 1 == r.code.size() ? "]}" : ",");
            std::fprintf(fp, "%s\n", i + 1 == c5_ils.size() ? "" : ",");
        }
        std::fprintf(fp, "  ],\n  \"linear_codes\": [\n");
        int first = 1;
        for (const auto& w : lin_wits) {
            if (w.q != 5) continue;
            if (!first) std::fprintf(fp, ",\n");
            first = 0;
            std::fprintf(fp, "    {\"name\": \"%s\", \"q\": %d, \"d\": %d, \"k\": %d, \"r\": %d, \"rate\": %.9f, "
                             "\"max_load_int\": %lld, \"cap_int\": %lld, \"sigma2\": %.9f, \"kap3\": %.9f, "
                             "\"T3_tot\": %.9f, \"cov_ratio\": %.9f, \"H\": [",
                         w.name.c_str(), w.q, w.d, w.k, w.r, w.rate,
                         (long long)w.max_load_int, (long long)w.cap_int, w.sigma2, w.kap3, w.T3_tot, w.cov_ratio);
            for (int ri = 0; ri < w.r; ++ri) {
                std::fprintf(fp, "[");
                for (int cj = 0; cj < w.d; ++cj) std::fprintf(fp, "%d%s", w.H[ri * w.d + cj], cj + 1 == w.d ? "]" : ",");
                std::fprintf(fp, "%s", ri + 1 == w.r ? "]}" : ",");
            }
        }
        std::fprintf(fp, "\n  ]\n}\n");
        std::fclose(fp);
    }

    // Export C7 quiet witnesses JSON
    {
        FILE* fp = std::fopen("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_c7_quiet_witnesses.json", "w");
        std::fprintf(fp, "{\n  \"defensive_alert\": %s,\n  \"nonlinear_ils\": [\n", defensive_alert ? "true" : "false");
        for (size_t i = 0; i < c7_ils.size(); ++i) {
            const auto& r = c7_ils[i];
            std::fprintf(fp, "    {\"d\": %d, \"M\": %zu, \"rate\": %.9f, \"max_load_int\": %lld, \"cap_int\": %lld, \"code_ids\": [",
                         r.d, r.code.size(), std::pow((double)r.code.size(), 1.0 / r.d),
                         (long long)r.max_load, (long long)r.cap);
            for (size_t j = 0; j < r.code.size(); ++j) std::fprintf(fp, "%d%s", r.code[j], j + 1 == r.code.size() ? "]}" : ",");
            std::fprintf(fp, "%s\n", i + 1 == c7_ils.size() ? "" : ",");
        }
        std::fprintf(fp, "  ],\n  \"linear_codes\": [\n");
        int first = 1;
        for (const auto& w : lin_wits) {
            if (w.q != 7) continue;
            if (!first) std::fprintf(fp, ",\n");
            first = 0;
            std::fprintf(fp, "    {\"name\": \"%s\", \"q\": %d, \"d\": %d, \"k\": %d, \"r\": %d, \"rate\": %.9f, "
                             "\"max_load_int\": %lld, \"cap_int\": %lld, \"sigma2\": %.9f, \"kap3\": %.9f, "
                             "\"T3_tot\": %.9f, \"cov_ratio\": %.9f, \"H\": [",
                         w.name.c_str(), w.q, w.d, w.k, w.r, w.rate,
                         (long long)w.max_load_int, (long long)w.cap_int, w.sigma2, w.kap3, w.T3_tot, w.cov_ratio);
            for (int ri = 0; ri < w.r; ++ri) {
                std::fprintf(fp, "[");
                for (int cj = 0; cj < w.d; ++cj) std::fprintf(fp, "%d%s", w.H[ri * w.d + cj], cj + 1 == w.d ? "]" : ",");
                std::fprintf(fp, "%s", ri + 1 == w.r ? "]}" : ",");
            }
        }
        std::fprintf(fp, "\n  ],\n  \"spectral_adversaries\": [\n");
        for (size_t i = 0; i < spec_advs.size(); ++i) {
            const auto& r = spec_advs[i];
            std::fprintf(fp, "    {\"name\": \"%s\", \"d\": %d, \"is_astar\": %s, \"M\": %zu, \"rate\": %.9f, "
                             "\"max_load\": %.9f, \"sigma2\": %.9f, \"kap3\": %.9f, \"T3_tot\": %.9f, \"cov_ratio\": %.9f, \"code_ids\": [",
                         r.name.c_str(), r.d, r.is_astar ? "true" : "false", r.code.size(),
                         std::pow((double)r.code.size(), 1.0 / r.d), r.max_load, r.sigma2, r.kap3, r.T3_tot, r.cov_ratio);
            for (size_t j = 0; j < r.code.size(); ++j) std::fprintf(fp, "%d%s", r.code[j], j + 1 == r.code.size() ? "]}" : ",");
            std::fprintf(fp, "%s\n", i + 1 == spec_advs.size() ? "" : ",");
        }
        std::fprintf(fp, "  ]\n}\n");
        std::fclose(fp);
    }

    std::printf("\nExported Forge 2 witnesses to forge2_c5_quiet58_witnesses.json & forge2_c7_quiet_witnesses.json\n");
    return 0;
}
