
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iostream>
#include <vector>

// Exact bit-sliced uint64 POPCOUNT solver on C_7^{box 2} [x] G_4 (49 bits per G_4 fiber!)
// State X[y] (uint64_t, bits 0..48) fits in 363 * 8 = 2.9 KB (100% L1 cache!).
// Conflict check of candidate (u in 0..48, y in 0..N4-1) against X:
//   deg = sum_{y' in N_{G4}[y]} __builtin_popcountll(X[y'] & adj49[u])!

struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        return s = x;
    }
    inline uint32_t u32(uint32_t n) { return (uint32_t)(next() % n); }
    inline double dbl() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

int main(int argc, char** argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s g4_adj.bin seed_x.bin secs out_x.bin\n", argv[0]);
        return 1;
    }
    const char* adj_path = argv[1];
    const char* seed_path = argv[2];
    int run_secs = atoi(argv[3]);
    const char* out_path = argv[4];

    // Load G4 adjacency (including self!)
    FILE* fa = fopen(adj_path, "rb");
    int32_t N4 = 0;
    if (fread(&N4, 4, 1, fa) != 1) return 2;
    std::vector<std::vector<int>> g4_nbr(N4);
    for (int i = 0; i < N4; ++i) {
        int32_t deg = 0;
        if (fread(&deg, 4, 1, fa) != 1) return 3;
        g4_nbr[i].resize(deg);
        if (deg > 0 && fread(g4_nbr[i].data(), 4, deg, fa) != (size_t)deg) return 4;
    }
    fclose(fa);

    // Precompute closed neighborhood bitmasks of C_7^2 (49 vertices: u = 7*a + b)
    uint64_t adj49[49];
    uint64_t mask49 = (1ULL << 49) - 1ULL;
    for (int a = 0; a < 7; ++a) {
        for (int b = 0; b < 7; ++b) {
            int u = 7 * a + b;
            uint64_t m = 0;
            for (int da = -1; da <= 1; ++da) {
                for (int db = -1; db <= 1; ++db) {
                    int na = (a + da + 7) % 7;
                    int nb = (b + db + 7) % 7;
                    m |= (1ULL << (7 * na + nb));
                }
            }
            adj49[u] = m;
        }
    }

    // Load initial seed X0[N4] (uint64_t)
    std::vector<uint64_t> X0(N4, 0);
    FILE* fs = fopen(seed_path, "rb");
    if (fread(X0.data(), 8, N4, fs) != (size_t)N4) return 5;
    fclose(fs);

    auto calc_edges = [&](const std::vector<uint64_t>& X) -> int {
        int e = 0;
        for (int y = 0; y < N4; ++y) {
            uint64_t m = X[y];
            while (m) {
                int u = __builtin_ctzll(m);
                m &= m - 1;
                uint64_t am = adj49[u];
                for (int yp : g4_nbr[y]) {
                    e += __builtin_popcountll(X[yp] & am);
                }
                e -= 1; // subtract self
            }
        }
        return e / 2;
    };

    auto calc_sz = [&](const std::vector<uint64_t>& X) -> int {
        int c = 0;
        for (int y = 0; y < N4; ++y) c += __builtin_popcountll(X[y]);
        return c;
    };

    // Fast exact 49-bit free-mask for fiber y: bits u in 0..48 with ZERO conflict in X!
    // Wait: (u, y) has 0 conflict iff for all yp in g4_nbr[y], (X[yp] & adj49[u]) == 0!
    // Equivalently, compute union U = OR_{yp in g4_nbr[y]} X[yp] (just a few ORs!!),
    // then (u, y) is free iff (U & adj49[u]) == 0!!
    // EVEN FASTER: Dilate U in C_7^2 using 2D 49-bit cyclic shift ORs (6 ops total!) ->
    // free_mask(y) = (~dilate49(U)) & mask49!!
    auto dilate49 = [&](uint64_t U) -> uint64_t {
        // Horizontal dilation (+-1 in b within each 7-bit row)
        // Row mask for bit 0 of each row: 0x000040810204081ULL? Let's precompute row-shift masks!
        uint64_t H = U;
        uint64_t out = 0;
        for (int r = 0; r < 7; ++r) {
            uint64_t row = (U >> (7 * r)) & 0x7FULL;
            uint64_t r_l = ((row << 1) | (row >> 6)) & 0x7FULL;
            uint64_t r_r = ((row >> 1) | (row << 6)) & 0x7FULL;
            out |= ((row | r_l | r_r) << (7 * r));
        }
        // Vertical dilation (+-1 row mod 7 = shift by +-7 bits cyclic in 49 bits!)
        uint64_t up = ((out << 7) | (out >> 42)) & mask49;
        uint64_t dn = ((out >> 7) | (out << 42)) & mask49;
        return (out | up | dn) & mask49;
    };

    auto union_nbr = [&](const std::vector<uint64_t>& X, int y) -> uint64_t {
        uint64_t U = 0;
        for (int yp : g4_nbr[y]) U |= X[yp];
        return U;
    };

    std::vector<uint64_t> bestX = X0;
    int best_sz = calc_sz(bestX);
    printf("Init seed: |I|=%d, edges=%d, N4=%d (total manifold = %d)\n", best_sz, calc_edges(bestX), N4, 49 * N4);
    fflush(stdout);

    // Multi-restart bit-sliced SA + 1-2 swap + k-fiber ruin-and-recreate!
    // Uses soft-conflict SA (penalizing edges) + hard-core exact greedy/1-2 repair!
    Rng rng(2026120599ULL);
    time_t t_start = time(nullptr);
    int restarts = 0;
    uint64_t total_steps = 0;

    while (time(nullptr) - t_start < run_secs) {
        restarts++;
        std::vector<uint64_t> X(N4, 0);
        int cur_sz = 0;
        if (restarts % 4 == 1) {
            X = bestX;
            // Ruin 15%-40% of random fibers!
            int ruin_n = 15 + rng.u32(120);
            for (int r = 0; r < ruin_n; ++r) {
                int y = rng.u32(N4);
                X[y] = 0;
            }
            cur_sz = calc_sz(X);
        } else if (restarts % 4 == 2) {
            // Ruin a connected ball of fibers in G4 (cavity ruin!)
            X = bestX;
            int yc = rng.u32(N4);
            X[yc] = 0;
            for (int yp : g4_nbr[yc]) {
                X[yp] = 0;
                if (rng.u32(2) == 0) {
                    for (int ypp : g4_nbr[yp]) X[ypp] = 0;
                }
            }
            cur_sz = calc_sz(X);
        } else {
            // Fresh random from empty!
            X.assign(N4, 0);
            cur_sz = 0;
        }

        // Greedy maximal fill using exact dilate49!
        auto greedy_fill = [&]() {
            std::vector<int> perm(N4);
            for (int i = 0; i < N4; ++i) perm[i] = i;
            for (int i = N4 - 1; i > 0; --i) std::swap(perm[i], perm[rng.u32(i + 1)]);
            for (int y : perm) {
                uint64_t fm = (~dilate49(union_nbr(X, y))) & mask49;
                while (fm) {
                    // Pick random bit in fm
                    int cnt = __builtin_popcountll(fm);
                    int k = rng.u32(cnt);
                    uint64_t tmp = fm;
                    while (k--) tmp &= tmp - 1;
                    int u = __builtin_ctzll(tmp);
                    X[y] |= (1ULL << u);
                    cur_sz++;
                    fm &= ~adj49[u];
                }
            }
        };

        greedy_fill();

        // Fast bit-sliced 1-2 swap + plateau walk loop!
        int no_imp = 0;
        for (int step = 0; step < 80000; ++step) {
            total_steps++;
            int y = rng.u32(N4);
            uint64_t xy = X[y];
            if (xy == 0) continue;
            // Pick a random active bit u in X[y]
            int cnt = __builtin_popcountll(xy);
            int k = rng.u32(cnt);
            uint64_t tmp = xy;
            while (k--) tmp &= tmp - 1;
            int u = __builtin_ctzll(tmp);

            // Remove (u, y)
            X[y] &= ~(1ULL << u);
            cur_sz--;

            // Check ALL neighboring fibers yp in g4_nbr[y] for newly freed bits!
            // Collect up to 64 free candidates (u', yp)
            int cand_y[128], cand_u[128], nc = 0;
            for (int yp : g4_nbr[y]) {
                uint64_t fm = (~dilate49(union_nbr(X, yp))) & mask49;
                while (fm && nc < 128) {
                    int b = __builtin_ctzll(fm);
                    fm &= fm - 1;
                    if (yp == y && b == u) continue;
                    cand_y[nc] = yp;
                    cand_u[nc] = b;
                    nc++;
                }
            }

            // Look for a non-adjacent pair (2-for-1 improvement!)
            bool improved = false;
            if (nc >= 2) {
                // Quick check for non-adjacent pair
                for (int i = 0; i < nc && !improved; ++i) {
                    int y1 = cand_y[i], u1 = cand_u[i];
                    uint64_t a1 = adj49[u1];
                    for (int j = i + 1; j < nc; ++j) {
                        int y2 = cand_y[j], u2 = cand_u[j];
                        bool adj_pair = false;
                        if (a1 & (1ULL << u2)) {
                            // Check if y2 in g4_nbr[y1]
                            for (int yn : g4_nbr[y1]) {
                                if (yn == y2) { adj_pair = true; break; }
                            }
                        }
                        if (!adj_pair) {
                            X[y1] |= (1ULL << u1);
                            X[y2] |= (1ULL << u2);
                            cur_sz += 2;
                            improved = true;
                            break;
                        }
                    }
                }
            }

            if (improved) {
                greedy_fill();
                no_imp = 0;
                if (cur_sz > best_sz) {
                    best_sz = cur_sz;
                    bestX = X;
                    printf("[NEW BEST r=%d steps=%llu t=%lds] |I|=%d (rate=%.6f, edges=%d)\n",
                           restarts, (unsigned long long)total_steps, (long)(time(nullptr) - t_start),
                           best_sz, pow((double)best_sz, 1.0 / 6.0), calc_edges(bestX));
                    fflush(stdout);
                }
            } else if (nc >= 1 && (rng.u32(100) < 35)) {
                // 1-for-1 plateau move (escape local glass!)
                int pick = rng.u32(nc);
                X[cand_y[pick]] |= (1ULL << cand_u[pick]);
                cur_sz++;
                no_imp++;
            } else {
                // Revert
                X[y] |= (1ULL << u);
                cur_sz++;
                no_imp++;
            }
            if (no_imp > 15000) break;
        }
    }

    printf("DONE restarts=%d total_steps=%llu best_sz=%d (rate=%.6f) edges=%d\n",
           restarts, (unsigned long long)total_steps, best_sz, pow((double)best_sz, 1.0 / 6.0), calc_edges(bestX));
    FILE* fo = fopen(out_path, "wb");
    fwrite(bestX.data(), 8, N4, fo);
    fclose(fo);
    return 0;
}
