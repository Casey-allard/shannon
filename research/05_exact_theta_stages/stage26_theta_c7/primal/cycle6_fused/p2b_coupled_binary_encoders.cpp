/*
 * Stage 26 Fused Cycle 6 — Probe P2b (Part 2):
 * Ultra-Fast 3-Cycle SWAR (7-bit Mask) 12T C++ Engine for Genuinely Coupled
 * Rank-4, Rank-5, Rank-6, Rank-7, and Nonlinear Quadratic Binary Encoders
 * E: F_2^{12} -> Z_7^7 (4,096 messages; Break-Gate: >= 3,904 conflict-free => 3.25891 > 3.25884075).
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it moves the certified asymptotic corridor
 *  3.258840750759 < Theta(C_7) <= 3.317667207395 upward directly by discovering
 *  a genuinely coupled (non-split-block, triple-rank 11-12) rank>=4 binary
 *  encoder E: F_2^{12} -> Z_7^7 with >= 3,904 conflict-free words in C_7^{box 7}
 *  (rate >= 3.258914 > 3.258840750759) — or establishes the exact conflict/peel
 *  scaling obstruction across ranks r = 4, 5, 6, 7 and nonlinear quadratic lookups."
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

// Exact 3-cycle branchless SWAR conflict test for d <= 7 coordinates!
// Each coordinate j in {0..d-1} occupies byte j (bits 0..6 hold 2-bit cyclic arc {c, (c+1)%7}, bit 7 == 0).
// Two words W_a, W_b conflict in C_7^{box d} iff EVERY lane j in 0..d-1 has (lane_a & lane_b) != 0!
static uint64_t LETTER_BYTE[7];
static uint64_t SWAR_ADD_MASK[8];
static uint64_t SWAR_HI_MASK[8];

static void init_swar_tables() {
    for (int c = 0; c < 7; ++c) {
        LETTER_BYTE[c] = (1ULL << c) | (1ULL << ((c + 1) % 7));
    }
    for (int d = 1; d <= 7; ++d) {
        uint64_t a = 0, h = 0;
        for (int j = 0; j < d; ++j) {
            a |= (0x7FULL << (8 * j));
            h |= (0x80ULL << (8 * j));
        }
        SWAR_ADD_MASK[d] = a;
        SWAR_HI_MASK[d] = h;
    }
}

static inline bool swar_conflict(uint64_t wa, uint64_t wb, int d) {
    uint64_t m = wa & wb;
    return (((m + SWAR_ADD_MASK[d]) & SWAR_HI_MASK[d]) == SWAR_HI_MASK[d]);
}

// Compute GF(2) rank of a set of 12-bit row vectors
static int gf2_rank(std::vector<uint32_t> rows) {
    int r = 0;
    for (int bit = 15; bit >= 0; --bit) {
        int piv = -1;
        for (int i = r; i < (int)rows.size(); ++i) {
            if ((rows[i] >> bit) & 1U) { piv = i; break; }
        }
        if (piv < 0) continue;
        std::swap(rows[r], rows[piv]);
        for (int i = 0; i < (int)rows.size(); ++i) {
            if (i != r && ((rows[i] >> bit) & 1U)) rows[i] ^= rows[r];
        }
        r++;
    }
    return r;
}

struct CoupledProjection {
    std::string name;
    int d;
    int k_bits;
    int rank;
    bool quadratic;
    // addr[j][m] in [0 .. (1<<rank)-1] for j in 0..d-1, m in 0..(1<<k_bits)-1
    std::vector<std::vector<uint16_t>> addr;
    // bucket[j][a] = list of message indices m with addr[j][m] == a
    std::vector<std::vector<std::vector<int>>> bucket;
    int min_pair_rank;
    int min_triple_rank;
};

static CoupledProjection build_coupled_projection(
    const std::string& name, int d, int k_bits, int rank, bool quadratic, uint64_t seed
) {
    std::mt19937_64 rng(seed);
    int n_lin = quadratic ? (rank - 1) : rank;
    int M = 1 << k_bits;
    uint32_t mask_k = (1U << k_bits) - 1U;

    // Search for maximally-coupled binary matrices L_0..L_{d-1} maximizing (min_pair_rank, min_triple_rank)
    std::vector<std::vector<uint32_t>> best_L(d, std::vector<uint32_t>(n_lin, 0));
    int best_pr = -1, best_tr = -1;

    int n_cand = (d == 3) ? 40 : 250;
    for (int att = 0; att < n_cand; ++att) {
        std::vector<std::vector<uint32_t>> L(d, std::vector<uint32_t>(n_lin, 0));
        bool ok = true;
        for (int j = 0; j < d; ++j) {
            for (int tries = 0; tries < 50; ++tries) {
                for (int r = 0; r < n_lin; ++r) L[j][r] = (uint32_t)(rng() & mask_k);
                if (gf2_rank(L[j]) == n_lin) break;
            }
            if (gf2_rank(L[j]) < n_lin) { ok = false; break; }
        }
        if (!ok) continue;

        int mpr = 99, mtr = 99;
        for (int i = 0; i < d; ++i) {
            for (int j = i + 1; j < d; ++j) {
                std::vector<uint32_t> comb = L[i];
                comb.insert(comb.end(), L[j].begin(), L[j].end());
                int rk = gf2_rank(comb);
                if (rk < mpr) mpr = rk;
            }
        }
        if (d >= 3) {
            for (int i = 0; i < d; ++i)
                for (int j = i + 1; j < d; ++j)
                    for (int l = j + 1; l < d; ++l) {
                        std::vector<uint32_t> comb = L[i];
                        comb.insert(comb.end(), L[j].begin(), L[j].end());
                        comb.insert(comb.end(), L[l].begin(), L[l].end());
                        int rk = gf2_rank(comb);
                        if (rk < mtr) mtr = rk;
                    }
        } else {
            mtr = mpr;
        }
        if (mpr > best_pr || (mpr == best_pr && mtr > best_tr)) {
            best_pr = mpr; best_tr = mtr; best_L = L;
            // Optimal achievable pair/triple ranks hit early?
            if (best_pr >= std::min(2 * n_lin, k_bits) && best_tr >= std::min(3 * n_lin, k_bits)) break;
        }
    }

    // Optional quadratic bent-like bit q_j(m) = parity( (m & A_j) & ((m >> sh_j) & B_j) )
    std::vector<std::array<uint32_t, 6>> quad_pairs(d);
    if (quadratic) {
        for (int j = 0; j < d; ++j) {
            for (int p = 0; p < 6; ++p) quad_pairs[j][p] = (uint32_t)(rng() & mask_k);
        }
    }

    CoupledProjection P;
    P.name = name;
    P.d = d;
    P.k_bits = k_bits;
    P.rank = rank;
    P.quadratic = quadratic;
    P.min_pair_rank = best_pr;
    P.min_triple_rank = best_tr;
    P.addr.assign(d, std::vector<uint16_t>(M, 0));
    P.bucket.assign(d, std::vector<std::vector<int>>(1 << rank));

    for (int j = 0; j < d; ++j) {
        for (int m = 0; m < M; ++m) {
            uint16_t a = 0;
            for (int r = 0; r < n_lin; ++r) {
                if (__builtin_parity((uint32_t)m & best_L[j][r])) a |= (uint16_t)(1U << r);
            }
            if (quadratic) {
                int q = 0;
                for (int p = 0; p < 6; p += 2) {
                    int b1 = __builtin_parity((uint32_t)m & quad_pairs[j][p]);
                    int b2 = __builtin_parity((uint32_t)m & quad_pairs[j][p + 1]);
                    q ^= (b1 & b2);
                }
                if (q) a |= (uint16_t)(1U << n_lin);
            }
            P.addr[j][m] = a;
            P.bucket[j][a].push_back(m);
        }
    }
    return P;
}

struct EncoderOutcome {
    int64_t min_conflicts;
    int peeled_indep;
    int64_t final_conflicts;
};

// Exact max-degree peeling to extract a 100%-verified independent set from the M codewords!
static int exact_peel_indep(const std::vector<uint64_t>& words, int d) {
    int M = (int)words.size();
    std::vector<std::vector<int>> adj(M);
    for (int i = 0; i < M; ++i) {
        uint64_t wi = words[i];
        for (int j = i + 1; j < M; ++j) {
            if (swar_conflict(wi, words[j], d)) {
                adj[i].push_back(j);
                adj[j].push_back(i);
            }
        }
    }
    std::vector<int> deg(M);
    std::vector<uint8_t> alive(M, 1);
    for (int i = 0; i < M; ++i) deg[i] = (int)adj[i].size();
    int rem = M;
    while (true) {
        int worst = -1, md = 0;
        for (int i = 0; i < M; ++i) {
            if (alive[i] && deg[i] > md) { md = deg[i]; worst = i; }
        }
        if (md == 0) break;
        alive[worst] = 0;
        rem--;
        for (int nb : adj[worst]) if (alive[nb]) deg[nb]--;
    }
    // Verify 0 remaining conflicts!
    std::vector<uint64_t> kept;
    kept.reserve(rem);
    for (int i = 0; i < M; ++i) if (alive[i]) kept.push_back(words[i]);
    for (size_t a = 0; a < kept.size(); ++a)
        for (size_t b = a + 1; b < kept.size(); ++b)
            if (swar_conflict(kept[a], kept[b], d)) {
                std::fprintf(stderr, "FATAL: peeled witness invalid!\n");
                std::exit(1);
            }
    return rem;
}

// Fast Simulated Annealing optimizing lookup tables T[j][0 .. (1<<rank)-1] using exact incremental SWAR deltas!
static EncoderOutcome optimize_encoder_trial(const CoupledProjection& P, int sa_steps, uint64_t seed) {
    const int d = P.d;
    const int M = 1 << P.k_bits;
    const int R = 1 << P.rank;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Initialize balanced lookup tables (using optimal-Bessel [3,2,3,2,2,2,2] for rank 4!)
    std::vector<std::vector<uint8_t>> T(d, std::vector<uint8_t>(R, 0));
    for (int j = 0; j < d; ++j) {
        if (P.rank == 4) {
            static const uint8_t prof4[16] = {0,0,0, 1,1, 2,2,2, 3,3, 4,4, 5,5, 6,6};
            for (int a = 0; a < 16; ++a) T[j][a] = prof4[a];
        } else {
            for (int a = 0; a < R; ++a) T[j][a] = (uint8_t)(a % 7);
        }
        std::shuffle(T[j].begin(), T[j].end(), rng);
    }

    // Build initial SWAR words
    std::vector<uint64_t> W(M, 0);
    for (int m = 0; m < M; ++m) {
        uint64_t w = 0;
        for (int j = 0; j < d; ++j) w |= (LETTER_BYTE[T[j][P.addr[j][m]]] << (8 * j));
        W[m] = w;
    }

    // Exact initial conflict count
    int64_t cur_conf = 0;
    for (int i = 0; i < M; ++i) {
        uint64_t wi = W[i];
        for (int j = i + 1; j < M; ++j) {
            if (swar_conflict(wi, W[j], d)) cur_conf++;
        }
    }

    int64_t best_conf = cur_conf;
    std::vector<uint64_t> best_W = W;

    // Pre-mark bucket membership for O(1) inside-vs-outside checks during incremental delta
    std::vector<uint8_t> in_bkt(M, 0);
    double T_start = (d <= 3) ? 4.0 : (d <= 5 ? 25.0 : 80.0);
    double T_end = 0.25;

    for (int step = 0; step < sa_steps && best_conf > 0; ++step) {
        int j = (int)(rng() % d);
        int a = (int)(rng() % R);
        const auto& bkt = P.bucket[j][a];
        if (bkt.empty()) continue;

        uint8_t old_c = T[j][a];
        uint8_t new_c = (uint8_t)((old_c + 1 + (int)(rng() % 6)) % 7);

        uint64_t lane_clear = ~(0xFFULL << (8 * j));
        uint64_t new_lane = LETTER_BYTE[new_c] << (8 * j);

        // Compute EXACT delta in conflict count!
        // Note: pairs (u, v) BOTH inside bkt ALWAYS have identical letter in coord j (distance 0)
        // both before AND after the change, so their conflict status NEVER CHANGES!
        // Only pairs (u in bkt, v NOT in bkt) can change!
        for (int u : bkt) in_bkt[u] = 1;
        int64_t delta = 0;
        const uint64_t add_m = SWAR_ADD_MASK[d];
        const uint64_t hi_m = SWAR_HI_MASK[d];

        for (int u : bkt) {
            uint64_t wu_old = W[u];
            uint64_t wu_new = (wu_old & lane_clear) | new_lane;
            for (int v = 0; v < M; ++v) {
                if (in_bkt[v]) continue;
                uint64_t wv = W[v];
                int c_old = ((((wu_old & wv) + add_m) & hi_m) == hi_m);
                int c_new = ((((wu_new & wv) + add_m) & hi_m) == hi_m);
                delta += (c_new - c_old);
            }
        }
        for (int u : bkt) in_bkt[u] = 0;

        double frac = (double)step / (double)sa_steps;
        double temp = T_start * std::pow(T_end / T_start, frac);
        if (delta <= 0 || u01(rng) < std::exp(-(double)delta / temp)) {
            T[j][a] = new_c;
            cur_conf += delta;
            for (int u : bkt) W[u] = (W[u] & lane_clear) | new_lane;
            if (cur_conf < best_conf) {
                best_conf = cur_conf;
                best_W = W;
            }
        }
    }

    // Recompute exact conflict count on best_W from scratch as sanity check!
    int64_t chk = 0;
    for (int i = 0; i < M; ++i)
        for (int j = i + 1; j < M; ++j)
            if (swar_conflict(best_W[i], best_W[j], d)) chk++;
    if (chk != best_conf) {
        std::fprintf(stderr, "FATAL: incremental SWAR delta mismatch (%lld vs %lld)!\n",
                     (long long)chk, (long long)best_conf);
        std::exit(1);
    }

    int peel = exact_peel_indep(best_W, d);
    return EncoderOutcome{best_conf, peel, chk};
}

static void run_arch(const std::string& name, int d, int k_bits, int rank, bool quadratic,
                     int n_proj, int trials_per_proj, int sa_steps) {
    int M = 1 << k_bits;
    double gate_pow = std::pow(3.258840750759, d);

    int64_t best_conf = 1LL << 60;
    int best_peel = 0;
    int best_pr = 0, best_tr = 0;

    int total_jobs = n_proj * trials_per_proj;
    std::vector<CoupledProjection> projs(n_proj);
    for (int p = 0; p < n_proj; ++p) {
        projs[p] = build_coupled_projection(name, d, k_bits, rank, quadratic,
                                            2026000ULL + 10000 * d + 1000 * rank + 97 * p + (quadratic ? 500 : 0));
    }
    best_pr = projs[0].min_pair_rank;
    best_tr = projs[0].min_triple_rank;

    std::vector<EncoderOutcome> outs(total_jobs);
    #pragma omp parallel for schedule(dynamic)
    for (int job = 0; job < total_jobs; ++job) {
        int p = job / trials_per_proj;
        int t = job % trials_per_proj;
        outs[job] = optimize_encoder_trial(projs[p], sa_steps, 7770000ULL + 131 * job + 1000 * rank);
    }

    for (const auto& o : outs) {
        if (o.min_conflicts < best_conf) best_conf = o.min_conflicts;
        if (o.peeled_indep > best_peel) best_peel = o.peeled_indep;
    }

    std::printf("  %-26s | d=%d, M=%4d, r=%d (pair_rk>=%2d, trip_rk>=%2d) | min_conf=%7lld | "
                "best_peel=%4d (rate=%.5f, Gate=%.1f)\n",
                name.c_str(), d, M, rank, best_pr, best_tr, (long long)best_conf,
                best_peel, std::pow((double)best_peel, 1.0 / d), gate_pow);
    std::fflush(stdout);
}

int main() {
    init_swar_tables();
    std::printf("=== Stage 26 Fused Cycle 6 — Probe P2b: Coupled Non-Cartesian Rank>=4 Binary Encoders (SWAR 12T) ===\n");
    std::printf("OMP threads = %d | Break-Gate d=7: >= 3,904 (rate 3.25891 > 3.258840750759)\n\n", omp_get_max_threads());
    std::fflush(stdout);

    // 1. Calibration d=3, k=5 (M=32, rank 4) -> should find 0 conflicts (32/32) from scratch!
    std::printf("--- CALIBRATION: d=3 (M=32, rank 4) & d=5 (M=512, Gate=368) ---\n");
    run_arch("Calib_d3_Coupled_r4",     3,  5, 4, false, 4, 3, 2500);
    run_arch("d5_M512_Coupled_r4",      5,  9, 4, false, 4, 3, 1800);
    run_arch("d5_M512_Coupled_r5",      5,  9, 5, false, 4, 3, 2500);
    run_arch("d5_M512_Coupled_Quad_r5", 5,  9, 5, true,  4, 3, 2500);

    // 2. MAIN BREAK-GATE: d=7, k=12 (M=4096, Gate >= 3,904!) across coupled r = 4, 5, 6, 7 & quadratic!
    std::printf("\n--- MAIN BREAK-GATE: d=7, M=4096 (Gate >= 3,904 => 3.25891 > 3.258840750759) ---\n");
    run_arch("d7_Coupled_Lin_r4",       7, 12, 4, false, 4, 3, 1400);
    run_arch("d7_Coupled_Lin_r5",       7, 12, 5, false, 4, 3, 2000);
    run_arch("d7_Coupled_Quad_r5",      7, 12, 5, true,  4, 3, 2000);
    run_arch("d7_Coupled_FullPair_r6",  7, 12, 6, false, 4, 3, 2600);
    run_arch("d7_Coupled_Quad_r6",      7, 12, 6, true,  4, 3, 2600);
    run_arch("d7_Coupled_Lin_r7",       7, 12, 7, false, 3, 2, 3200);

    return 0;
}
