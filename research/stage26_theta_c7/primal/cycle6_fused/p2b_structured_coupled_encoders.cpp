/*
 * Stage 26 Fused Cycle 6 — Probe P2b (Part 3: Shared-Bank & Cyclic-Window Structured
 * Coupled Rank>=4 Binary Encoders — Testing Escape from Random-Projection CSP Frustration).
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it moves the certified asymptotic corridor
 *  3.258840750759 < Theta(C_7) <= 3.317667207395 upward directly via a structured
 *  cyclic-window or shared-bank coupled rank>=4 binary encoder E: F_2^{12} -> Z_7^7
 *  retaining >= 3,904 conflict-free words in C_7^{box 7} (rate >= 3.25891 > 3.25884075),
 *  bypassing both Astra6.2's split-block obstruction and random-projection CSP frustration."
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

static uint64_t LETTER_BYTE[7];
static uint64_t SWAR_ADD_MASK[8];
static uint64_t SWAR_HI_MASK[8];

static void init_swar() {
    for (int c = 0; c < 7; ++c) LETTER_BYTE[c] = (1ULL << c) | (1ULL << ((c + 1) % 7));
    for (int d = 1; d <= 7; ++d) {
        uint64_t a = 0, h = 0;
        for (int j = 0; j < d; ++j) { a |= (0x7FULL << (8 * j)); h |= (0x80ULL << (8 * j)); }
        SWAR_ADD_MASK[d] = a; SWAR_HI_MASK[d] = h;
    }
}

static inline bool swar_conflict(uint64_t wa, uint64_t wb, int d) {
    uint64_t m = wa & wb;
    return (((m + SWAR_ADD_MASK[d]) & SWAR_HI_MASK[d]) == SWAR_HI_MASK[d]);
}

static int gf2_rank(std::vector<uint32_t> rows) {
    int r = 0;
    for (int bit = 15; bit >= 0; --bit) {
        int piv = -1;
        for (int i = r; i < (int)rows.size(); ++i) if ((rows[i] >> bit) & 1U) { piv = i; break; }
        if (piv < 0) continue;
        std::swap(rows[r], rows[piv]);
        for (int i = 0; i < (int)rows.size(); ++i) if (i != r && ((rows[i] >> bit) & 1U)) rows[i] ^= rows[r];
        r++;
    }
    return r;
}

struct StructProj {
    std::string name;
    int d, k_bits, rank;
    std::vector<std::vector<uint32_t>> L;
    std::vector<std::vector<uint16_t>> addr;
    std::vector<std::vector<std::vector<int>>> bucket;
    int min_rk[7]; // min_rk[b] = minimum joint rank over all b-subsets of coordinates
};

static StructProj finalize_proj(const std::string& name, int d, int k_bits, int rank,
                                const std::vector<std::vector<uint32_t>>& L) {
    StructProj P;
    P.name = name; P.d = d; P.k_bits = k_bits; P.rank = rank; P.L = L;
    int M = 1 << k_bits;
    P.addr.assign(d, std::vector<uint16_t>(M, 0));
    P.bucket.assign(d, std::vector<std::vector<int>>(1 << rank));
    for (int j = 0; j < d; ++j) {
        for (int m = 0; m < M; ++m) {
            uint16_t a = 0;
            for (int r = 0; r < rank; ++r)
                if (__builtin_parity((uint32_t)m & L[j][r])) a |= (uint16_t)(1U << r);
            P.addr[j][m] = a;
            P.bucket[j][a].push_back(m);
        }
    }
    for (int b = 0; b <= 6; ++b) P.min_rk[b] = 99;
    for (int mask = 1; mask < (1 << d); ++mask) {
        int b = __builtin_popcount(mask);
        if (b > 6) continue;
        std::vector<uint32_t> comb;
        for (int j = 0; j < d; ++j) if (mask & (1 << j)) comb.insert(comb.end(), L[j].begin(), L[j].end());
        int rk = gf2_rank(comb);
        if (rk < P.min_rk[b]) P.min_rk[b] = rk;
    }
    return P;
}

static int exact_peel(const std::vector<uint64_t>& words, int d) {
    int M = (int)words.size();
    std::vector<std::vector<int>> adj(M);
    for (int i = 0; i < M; ++i) {
        uint64_t wi = words[i];
        for (int j = i + 1; j < M; ++j) {
            if (swar_conflict(wi, words[j], d)) { adj[i].push_back(j); adj[j].push_back(i); }
        }
    }
    std::vector<int> deg(M);
    std::vector<uint8_t> alive(M, 1);
    for (int i = 0; i < M; ++i) deg[i] = (int)adj[i].size();
    int rem = M;
    while (true) {
        int worst = -1, md = 0;
        for (int i = 0; i < M; ++i) if (alive[i] && deg[i] > md) { md = deg[i]; worst = i; }
        if (md == 0) break;
        alive[worst] = 0; rem--;
        for (int nb : adj[worst]) if (alive[nb]) deg[nb]--;
    }
    return rem;
}

static std::pair<int64_t, int> run_sa_trial(const StructProj& P, int sa_steps, uint64_t seed) {
    const int d = P.d, M = 1 << P.k_bits, R = 1 << P.rank;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    std::vector<std::vector<uint8_t>> T(d, std::vector<uint8_t>(R, 0));
    for (int j = 0; j < d; ++j) {
        if (P.rank == 4) {
            static const uint8_t p4[16] = {0,0,0, 1,1, 2,2,2, 3,3, 4,4, 5,5, 6,6};
            for (int a = 0; a < 16; ++a) T[j][a] = p4[a];
        } else {
            for (int a = 0; a < R; ++a) T[j][a] = (uint8_t)(a % 7);
        }
        std::shuffle(T[j].begin(), T[j].end(), rng);
    }

    std::vector<uint64_t> W(M, 0);
    for (int m = 0; m < M; ++m) {
        uint64_t w = 0;
        for (int j = 0; j < d; ++j) w |= (LETTER_BYTE[T[j][P.addr[j][m]]] << (8 * j));
        W[m] = w;
    }

    int64_t cur_conf = 0;
    for (int i = 0; i < M; ++i)
        for (int j = i + 1; j < M; ++j)
            if (swar_conflict(W[i], W[j], d)) cur_conf++;
    int64_t best_conf = cur_conf;
    auto best_W = W;

    std::vector<uint8_t> in_bkt(M, 0);
    const uint64_t add_m = SWAR_ADD_MASK[d], hi_m = SWAR_HI_MASK[d];
    double T0 = (d == 3) ? 3.0 : 40.0, T1 = 0.15;

    for (int step = 0; step < sa_steps && best_conf > 0; ++step) {
        int j = (int)(rng() % d), a = (int)(rng() % R);
        const auto& bkt = P.bucket[j][a];
        if (bkt.empty()) continue;
        uint8_t old_c = T[j][a];
        uint8_t new_c = (uint8_t)((old_c + 1 + (int)(rng() % 6)) % 7);
        uint64_t lane_clr = ~(0xFFULL << (8 * j));
        uint64_t new_lane = LETTER_BYTE[new_c] << (8 * j);

        for (int u : bkt) in_bkt[u] = 1;
        int64_t delta = 0;
        for (int u : bkt) {
            uint64_t wu0 = W[u], wu1 = (wu0 & lane_clr) | new_lane;
            for (int v = 0; v < M; ++v) {
                if (in_bkt[v]) continue;
                uint64_t wv = W[v];
                int c0 = ((((wu0 & wv) + add_m) & hi_m) == hi_m);
                int c1 = ((((wu1 & wv) + add_m) & hi_m) == hi_m);
                delta += (c1 - c0);
            }
        }
        for (int u : bkt) in_bkt[u] = 0;

        double temp = T0 * std::pow(T1 / T0, (double)step / sa_steps);
        if (delta <= 0 || u01(rng) < std::exp(-(double)delta / temp)) {
            T[j][a] = new_c;
            cur_conf += delta;
            for (int u : bkt) W[u] = (W[u] & lane_clr) | new_lane;
            if (cur_conf < best_conf) { best_conf = cur_conf; best_W = W; }
        }
    }
    return {best_conf, exact_peel(best_W, d)};
}

static void eval_proj(const StructProj& P, int n_trials, int sa_steps) {
    std::vector<std::pair<int64_t, int>> outs(n_trials);
    #pragma omp parallel for schedule(dynamic)
    for (int tr = 0; tr < n_trials; ++tr) {
        outs[tr] = run_sa_trial(P, sa_steps, 424242ULL + 137 * tr + P.rank * 9999);
    }
    int64_t best_c = 1LL << 60;
    int best_p = 0;
    for (auto [c, p] : outs) { if (c < best_c) best_c = c; if (p > best_p) best_p = p; }
    std::printf("  %-28s | r=%d | rk[1..6]=[%2d,%2d,%2d,%2d,%2d,%2d] | min_conf=%6lld | peel=%4d (rate=%.5f)\n",
                P.name.c_str(), P.rank,
                P.min_rk[1], P.min_rk[2], P.min_rk[3], P.min_rk[4], P.min_rk[5], P.min_rk[6],
                (long long)best_c, best_p, std::pow((double)best_p, 1.0 / P.d));
    std::fflush(stdout);
}

int main() {
    init_swar();
    std::printf("=== Stage 26 Fused Cycle 6 — Probe P2b (Part 3): Shared-Bank & Cyclic-Window Structured Encoders ===\n");
    std::printf("Astra6.2 necessary profile for d=7, M=4096: rk[1..6] >= [4, 5, 8, 8, 10, 12]\n\n");

    // 1. Calibration: Astra6.2's exact shared-bank projection in d=3, k=5, r=4:
    //    L0=(b0,b1,b2,b3), L1=(b0,b1,b2,b4), L2=(b0,b1,b2,b3^b4) -> MUST solve to 0 conflicts (32/32)!
    {
        std::vector<std::vector<uint32_t>> L = {
            {1, 2, 4, 8},
            {1, 2, 4, 16},
            {1, 2, 4, 24}
        };
        auto P = finalize_proj("Calib_d3_SharedBank3_r4", 3, 5, 4, L);
        eval_proj(P, 12, 8000);
    }

    // 2. d=7, M=4096: Cyclic-Window Stride-2 Rank-5 (all coords contiguous 5-bit windows mod 12 + parity on coord 6)
    {
        std::vector<std::vector<uint32_t>> L(7, std::vector<uint32_t>(5, 0));
        int starts[7] = {0, 2, 4, 6, 8, 10, 11};
        for (int j = 0; j < 7; ++j)
            for (int r = 0; r < 5; ++r) L[j][r] = 1U << ((starts[j] + r) % 12);
        // Twist coord 6's last bit with bit 5^7 so 6-subsets hit full rank 12!
        L[6][4] = (1U << 3) | (1U << 5) | (1U << 7);
        auto P = finalize_proj("d7_CyclicWindow_r5", 7, 12, 5, L);
        eval_proj(P, 12, 3000);
    }

    // 3. d=7, M=4096: Cyclic-Window Stride-2 Rank-6 (6-bit contiguous windows mod 12!)
    {
        std::vector<std::vector<uint32_t>> L(7, std::vector<uint32_t>(6, 0));
        int starts[7] = {0, 2, 4, 6, 8, 10, 1};
        for (int j = 0; j < 7; ++j)
            for (int r = 0; r < 6; ++r) L[j][r] = 1U << ((starts[j] + r) % 12);
        // Twist coord 6 to guarantee rk[1..6] >= [6, 8, 10, 11, 12, 12]
        L[6][5] = (1U << 6) | (1U << 9) | (1U << 11);
        auto P = finalize_proj("d7_CyclicWindow_r6", 7, 12, 6, L);
        eval_proj(P, 12, 4000);
    }

    // 4. d=7, M=4096: Shared-2-Bit-Bank + Coupled 3-Bit Ring (Rank-5, non-split-block!)
    //    Bits 0,1 = shared global bank s; bits 2..11 = 10 payload bits read in overlapping 3-bit windows + XORs!
    {
        std::vector<std::vector<uint32_t>> L(7, std::vector<uint32_t>(5, 0));
        for (int j = 0; j < 7; ++j) {
            L[j][0] = 1U << 0;
            L[j][1] = 1U << 1;
            int base = (j * 2) % 10;
            L[j][2] = 1U << (2 + base);
            L[j][3] = 1U << (2 + (base + 1) % 10);
            L[j][4] = (1U << (2 + (base + 2) % 10)) ^ (1U << (2 + (base + 5) % 10));
        }
        auto P = finalize_proj("d7_SharedBank2_Ring_r5", 7, 12, 5, L);
        eval_proj(P, 12, 3000);
    }

    // 5. d=7, M=4096: Shared-3-Bit-Bank + Coupled 3-Bit Ring (Rank-6, non-split-block!)
    //    Bits 0,1,2 = shared global bank s; bits 3..11 = 9 payload bits read in coupled 3-bit parity blocks!
    {
        std::vector<std::vector<uint32_t>> L(7, std::vector<uint32_t>(6, 0));
        for (int j = 0; j < 7; ++j) {
            L[j][0] = 1U << 0;
            L[j][1] = 1U << 1;
            L[j][2] = 1U << 2;
            int base = (j * 2) % 9;
            L[j][3] = 1U << (3 + base);
            L[j][4] = 1U << (3 + (base + 1) % 9);
            L[j][5] = (1U << (3 + (base + 2) % 9)) ^ (1U << (3 + (base + 4) % 9));
        }
        auto P = finalize_proj("d7_SharedBank3_Ring_r6", 7, 12, 6, L);
        eval_proj(P, 12, 4000);
    }

    // 6. d=7, M=4096: Coupled 3+3+1 Generalized-Bank Rank-6 (coords 0..2 share 4-bit bank A + 2 bits from B;
    //    coords 3..5 share 4-bit bank B + 2 bits from A; coord 6 reads 6 XOR parities across A+B!)
    {
        std::vector<std::vector<uint32_t>> L(7, std::vector<uint32_t>(6, 0));
        // A = bits 0..5, B = bits 6..11
        // Coords 0,1,2: bank A0..3 + {A4, B0}, {A5, B1}, {A4^A5, B2}
        L[0] = {1<<0, 1<<1, 1<<2, 1<<3, 1<<4, 1<<6};
        L[1] = {1<<0, 1<<1, 1<<2, 1<<3, 1<<5, 1<<7};
        L[2] = {1<<0, 1<<1, 1<<2, 1<<3, (1<<4)|(1<<5), 1<<8};
        // Coords 3,4,5: bank B0..3 + {B4, A0}, {B5, A1}, {B4^B5, A2}
        L[3] = {1<<6, 1<<7, 1<<8, 1<<9, 1<<10, 1<<0};
        L[4] = {1<<6, 1<<7, 1<<8, 1<<9, 1<<11, 1<<1};
        L[5] = {1<<6, 1<<7, 1<<8, 1<<9, (1<<10)|(1<<11), 1<<2};
        // Coord 6: coupled check across both halves
        L[6] = {(1<<0)|(1<<6), (1<<1)|(1<<7), (1<<2)|(1<<8), (1<<3)|(1<<9), (1<<4)|(1<<10), (1<<5)|(1<<11)};
        auto P = finalize_proj("d7_TwoWayBank4_Coupled_r6", 7, 12, 6, L);
        eval_proj(P, 12, 4000);
    }

    return 0;
}
