#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

// Strong Iterated Local Search (ILS) + 1-2 swap + Tabu/SA solver for Cayley quotient graphs C_7^d / K
// Usage: ./search_quot_v2 <d> <dimK> <basis(dimK*d ints)> <restarts> <ils_steps> <seed> <out_path>
// Key speedups over v1:
//  - Works for any d in 3..6 and dimK in 1..2
//  - Dynamic local search: maintains exact independent set S, tracks cnt[v] (degree into S)
//  - Uses (1-out, k-in) swaps over N(u) intersect {cnt == 1} + greedy fill + random plateau 1-swaps
//  - Also runs soft-conflict Tabu-like SA perturbations (kicking k vertices in S or adding low-cnt vertices)

static uint64_t rng_state;
static inline uint64_t xorshift64(void) {
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    rng_state = x;
    return x;
}
static inline double rand_double(void) {
    return (xorshift64() >> 11) * (1.0 / 9007199254740992.0);
}
static inline int mod7(int x) { x %= 7; return x < 0 ? x + 7 : x; }
static inline int inv7(int x) {
    static const int inv[7] = {0, 1, 4, 5, 2, 3, 6};
    return inv[mod7(x)];
}

static int pow7(int e) { int r = 1; for (int i = 0; i < e; i++) r *= 7; return r; }

int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s d dimK basis... restarts ils_steps seed out_path\n", argv[0]);
        return 1;
    }
    int d = atoi(argv[1]);
    int dimK = atoi(argv[2]);
    if (d < 2 || d > 6 || dimK < 1 || dimK > 2 || dimK >= d) {
        fprintf(stderr, "Invalid d/dimK\n"); return 1;
    }
    int idx = 3;
    int B[2][6];
    for (int r = 0; r < dimK; r++)
        for (int c = 0; c < d; c++) B[r][c] = mod7(atoi(argv[idx++]));
    int restarts = atoi(argv[idx++]);
    int ils_steps = atoi(argv[idx++]);
    rng_state = (uint64_t)strtoull(argv[idx++], NULL, 10);
    if (!rng_state) rng_state = 123456789ULL;
    const char *out_path = argv[idx++];
    const char *seed_path = (idx < argc) ? argv[idx++] : "-";

    // Row-reduce B over F_7
    int piv_col[2] = {-1, -1}, is_piv[6] = {0};
    int r_done = 0;
    for (int c = 0; c < d && r_done < dimK; c++) {
        int piv = -1;
        for (int r = r_done; r < dimK; r++) if (B[r][c] != 0) { piv = r; break; }
        if (piv < 0) continue;
        if (piv != r_done) {
            for (int j = 0; j < d; j++) { int t = B[r_done][j]; B[r_done][j] = B[piv][j]; B[piv][j] = t; }
        }
        int iv = inv7(B[r_done][c]);
        for (int j = 0; j < d; j++) B[r_done][j] = mod7(B[r_done][j] * iv);
        for (int r = 0; r < dimK; r++) {
            if (r != r_done && B[r][c] != 0) {
                int f = B[r][c];
                for (int j = 0; j < d; j++) B[r][j] = mod7(B[r][j] - f * B[r_done][j]);
            }
        }
        piv_col[r_done] = c; is_piv[c] = 1; r_done++;
    }
    if (r_done != dimK) { printf("RANK_FAIL\n"); return 0; }

    int nfree = d - dimK;
    int free_col[6], nf = 0;
    for (int c = 0; c < d; c++) if (!is_piv[c]) free_col[nf++] = c;
    int N = pow7(nfree);
    int Ksz = pow7(dimK);

    // Check K is independent in C_7^d
    for (int t = 1; t < Ksz; t++) {
        int coef[2] = {t % 7, (t / 7) % 7};
        int all_small = 1;
        for (int j = 0; j < d; j++) {
            int val = 0;
            for (int r = 0; r < dimK; r++) val += coef[r] * B[r][j];
            val = mod7(val);
            if (!(val == 0 || val == 1 || val == 6)) { all_small = 0; break; }
        }
        if (all_small) { printf("INVALID_K\n"); return 0; }
    }

    // Build shifts in quotient
    int total_s = 1;
    for (int j = 0; j < d; j++) total_s *= 3;
    uint8_t *seen = calloc(N, 1);
    int *shifts = malloc(total_s * sizeof(int));
    int deg = 0;
    for (int m = 0; m < total_s; m++) {
        int v[6], x = m;
        for (int j = 0; j < d; j++) { v[j] = mod7((x % 3) - 1); x /= 3; }
        for (int r = 0; r < dimK; r++) {
            int f = v[piv_col[r]];
            if (f) for (int j = 0; j < d; j++) v[j] = mod7(v[j] - f * B[r][j]);
        }
        int id = 0;
        for (int k = 0; k < nfree; k++) id = id * 7 + v[free_col[k]];
        if (id != 0 && !seen[id]) { seen[id] = 1; shifts[deg++] = id; }
    }
    free(seen);

    int *sc = malloc(deg * nfree * sizeof(int));
    for (int e = 0; e < deg; e++) {
        int x = shifts[e];
        for (int k = nfree - 1; k >= 0; k--) { sc[e * nfree + k] = x % 7; x /= 7; }
    }
    free(shifts);

    int *adj = malloc((size_t)N * deg * sizeof(int));
    for (int u = 0; u < N; u++) {
        int c[6], x = u;
        for (int k = nfree - 1; k >= 0; k--) { c[k] = x % 7; x /= 7; }
        int *row = adj + (size_t)u * deg;
        for (int e = 0; e < deg; e++) {
            int id = 0;
            const int *se = sc + e * nfree;
            for (int k = 0; k < nfree; k++) {
                int z = c[k] + se[k];
                if (z >= 7) z -= 7;
                id = id * 7 + z;
            }
            row[e] = id;
        }
    }
    free(sc);

    uint8_t *inS = calloc(N, 1);
    uint16_t *cnt = calloc(N, sizeof(uint16_t));
    int *Slist = malloc(N * sizeof(int));
    int *pos = malloc(N * sizeof(int));
    int *free_v = malloc(N * sizeof(int));
    int *fpos = malloc(N * sizeof(int));
    int *tight = malloc(deg * sizeof(int));
    int *bestS = malloc(N * sizeof(int));
    int *curBestS = malloc(N * sizeof(int));
    int *order = malloc(N * sizeof(int));
    int bestM = 0;

    // Helper macros for exact independent set with free_v list (cnt[v]==0 && !inS[v])
    int M = 0, nfree_v = 0;
    #define FREE_ADD(w) do { fpos[w] = nfree_v; free_v[nfree_v++] = (w); } while (0)
    #define FREE_REM(w) do { int _p = fpos[w]; int _l = free_v[--nfree_v]; free_v[_p] = _l; fpos[_l] = _p; fpos[w] = -1; } while (0)
    #define ADD_V(u) do { \
        FREE_REM(u); inS[u] = 1; pos[u] = M; Slist[M++] = (u); \
        const int *_r = adj + (size_t)(u) * deg; \
        for (int _e = 0; _e < deg; _e++) { int _w = _r[_e]; if (cnt[_w]++ == 0 && !inS[_w]) FREE_REM(_w); } \
    } while (0)
    #define REM_V(u) do { \
        inS[u] = 0; int _p = pos[u]; int _l = Slist[--M]; Slist[_p] = _l; pos[_l] = _p; pos[u] = -1; \
        const int *_r = adj + (size_t)(u) * deg; \
        for (int _e = 0; _e < deg; _e++) { int _w = _r[_e]; if (--cnt[_w] == 0 && !inS[_w]) FREE_ADD(_w); } \
        if (cnt[u] == 0) FREE_ADD(u); \
    } while (0)
    #define RESET_STATE() do { \
        memset(inS, 0, N); memset(cnt, 0, N * sizeof(uint16_t)); \
        M = 0; nfree_v = N; \
        for (int _i = 0; _i < N; _i++) { free_v[_i] = _i; fpos[_i] = _i; pos[_i] = -1; } \
    } while (0)
    #define GREEDY_FILL() do { \
        while (nfree_v > 0) { \
            int _u = free_v[xorshift64() % (uint64_t)nfree_v]; \
            ADD_V(_u); \
        } \
    } while (0)

    // Use bit-array or stamp to check quick pair non-adjacency inside tight[]
    int *stamp = calloc(N, sizeof(int));
    int cur_stamp = 1;

    // Optional seed vertices in quotient (loaded from lifted points file in F_7^d)
    int *seedS = malloc(N * sizeof(int));
    int n_seed = 0;
    if (strcmp(seed_path, "-") != 0) {
        FILE *sf = fopen(seed_path, "r");
        if (sf) {
            uint8_t *s_seen = calloc(N, 1);
            int v[6];
            while (1) {
                int ok = 1;
                for (int j = 0; j < d; j++) if (fscanf(sf, "%d", &v[j]) != 1) { ok = 0; break; }
                if (!ok) break;
                for (int j = 0; j < d; j++) v[j] = mod7(v[j]);
                for (int r = 0; r < dimK; r++) {
                    int f = v[piv_col[r]];
                    if (f) for (int j = 0; j < d; j++) v[j] = mod7(v[j] - f * B[r][j]);
                }
                int id = 0;
                for (int k = 0; k < nfree; k++) id = id * 7 + v[free_col[k]];
                if (!s_seen[id]) { s_seen[id] = 1; seedS[n_seed++] = id; }
            }
            free(s_seen);
            fclose(sf);
        }
    }

    // 1-2 improvement loop + random plateau 1-swaps
    for (int rs = 0; rs < restarts; rs++) {
        RESET_STATE();
        if (rs == 0 && n_seed > 0) {
            for (int i = 0; i < n_seed; i++) {
                int u = seedS[i];
                if (!inS[u] && cnt[u] == 0) ADD_V(u);
            }
        }
        GREEDY_FILL();
        int curBestM = M;
        memcpy(curBestS, Slist, M * sizeof(int));
        if (M > bestM) { bestM = M; memcpy(bestS, Slist, M * sizeof(int)); }
        int no_imp = 0;

        for (int step = 0; step < ils_steps; step++) {
            // Greedy 1-out, >=2-in local search over shuffled Slist
            int improved = 1;
            while (improved) {
                improved = 0;
                // build shuffled indices of Slist
                for (int i = 0; i < M; i++) order[i] = Slist[i];
                for (int i = M - 1; i > 0; i--) {
                    int j = (int)(xorshift64() % (uint64_t)(i + 1));
                    int t = order[i]; order[i] = order[j]; order[j] = t;
                }
                for (int idxS = 0; idxS < M; idxS++) {
                    int u = order[idxS];
                    if (!inS[u]) continue;
                    const int *ru = adj + (size_t)u * deg;
                    int nt = 0;
                    for (int e = 0; e < deg; e++) {
                        int w = ru[e];
                        if (!inS[w] && cnt[w] == 1) tight[nt++] = w;
                    }
                    if (nt < 2) continue;
                    // Check if any two vertices in tight[] are non-adjacent
                    int fa = -1, fb = -1;
                    for (int a = 0; a < nt && fa < 0; a++) {
                        int wa = tight[a];
                        if (++cur_stamp == 0) { memset(stamp, 0, N * sizeof(int)); cur_stamp = 1; }
                        const int *ra = adj + (size_t)wa * deg;
                        for (int e = 0; e < deg; e++) stamp[ra[e]] = cur_stamp;
                        for (int b = a + 1; b < nt; b++) {
                            int wb = tight[b];
                            if (stamp[wb] != cur_stamp) { fa = wa; fb = wb; break; }
                        }
                    }
                    if (fa >= 0) {
                        REM_V(u);
                        ADD_V(fa);
                        ADD_V(fb);
                        GREEDY_FILL();
                        improved = 1;
                        break;
                    }
                }
            }

            if (M > curBestM) {
                curBestM = M;
                memcpy(curBestS, Slist, M * sizeof(int));
                no_imp = 0;
                if (M > bestM) {
                    bestM = M;
                    memcpy(bestS, Slist, M * sizeof(int));
                }
            } else {
                no_imp++;
            }

            // Perturbation: either plateau 1-swap (if tight has nt>=1) or kick 2-4 vertices & refill
            if (no_imp < 18) {
                // Do 1-3 random plateau 1-swaps (or 1-kick + fill)
                int did_swap = 0;
                for (int tries = 0; tries < 20; tries++) {
                    int u = Slist[xorshift64() % (uint64_t)M];
                    const int *ru = adj + (size_t)u * deg;
                    int nt = 0;
                    for (int e = 0; e < deg; e++) {
                        int w = ru[e];
                        if (!inS[w] && cnt[w] == 1) tight[nt++] = w;
                    }
                    if (nt >= 1) {
                        int w = tight[xorshift64() % (uint64_t)nt];
                        REM_V(u);
                        ADD_V(w);
                        GREEDY_FILL();
                        did_swap = 1;
                        break;
                    }
                }
                if (!did_swap && M > 0) {
                    int u = Slist[xorshift64() % (uint64_t)M];
                    REM_V(u);
                    GREEDY_FILL();
                }
            } else {
                // Strong kick from curBestS: force-add 2-3 random vertices (evicting their neighbors) and refill!
                RESET_STATE();
                for (int i = 0; i < curBestM; i++) ADD_V(curBestS[i]);
                int k_force = 1 + (int)(xorshift64() % 3);
                for (int kf = 0; kf < k_force; kf++) {
                    int v = (int)(xorshift64() % (uint64_t)N);
                    if (inS[v]) continue;
                    // Remove all neighbors of v in S
                    const int *rv = adj + (size_t)v * deg;
                    for (int e = 0; e < deg; e++) {
                        int w = rv[e];
                        if (inS[w]) REM_V(w);
                    }
                    ADD_V(v);
                }
                GREEDY_FILL();
                no_imp = 0;
            }
        }
    }

    // Exact verification in quotient
    memset(inS, 0, N);
    for (int i = 0; i < bestM; i++) inS[bestS[i]] = 1;
    for (int i = 0; i < bestM; i++) {
        const int *r = adj + (size_t)bestS[i] * deg;
        for (int e = 0; e < deg; e++) {
            if (inS[r[e]]) { fprintf(stderr, "CONFLICT ERROR!\n"); return 3; }
        }
    }

    printf("RESULT d=%d dimK=%d N=%d deg=%d best_S=%d lifted_M=%d\n", d, dimK, N, deg, bestM, bestM * Ksz);

    if (strcmp(out_path, "-") != 0) {
        FILE *fp = fopen(out_path, "w");
        if (!fp) { perror("fopen"); return 4; }
        for (int i = 0; i < bestM; i++) {
            int base[6] = {0}, x = bestS[i];
            for (int k = nfree - 1; k >= 0; k--) { base[free_col[k]] = x % 7; x /= 7; }
            for (int t = 0; t < Ksz; t++) {
                int coef[2] = {t % 7, (t / 7) % 7};
                for (int j = 0; j < d; j++) {
                    int val = base[j];
                    for (int r = 0; r < dimK; r++) val += coef[r] * B[r][j];
                    fprintf(fp, "%d%c", mod7(val), j == d - 1 ? '\n' : ' ');
                }
            }
        }
        fclose(fp);
    }
    return 0;
}
