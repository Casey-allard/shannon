#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

// Generic independent set solver on a Cayley quotient graph C_7^6 / K
// Usage: ./search_quot <dim_K> <v1_0..v1_5> [v2_0..v2_5] <restarts> <iters> <seed> <out_path>
// Prints best |S| and 7^dim_K * |S|, verifies exact zero-conflict in C_7^6, writes lifted points if out_path != "-"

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

static int pow7[7] = {1, 7, 49, 343, 2401, 16807, 117649};

static int mod7(int x) {
    x %= 7;
    return x < 0 ? x + 7 : x;
}

static int inv7(int x) {
    x = mod7(x);
    static const int inv[7] = {0, 1, 4, 5, 2, 3, 6};
    return inv[x];
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s dimK v1(6) [v2(6)] restarts iters seed out_path\n", argv[0]);
        return 1;
    }
    int dimK = atoi(argv[1]);
    int idx = 2;
    int B[2][6];
    for (int r = 0; r < dimK; r++) {
        for (int c = 0; c < 6; c++) B[r][c] = mod7(atoi(argv[idx++]));
    }
    int restarts = atoi(argv[idx++]);
    long iters = atol(argv[idx++]);
    rng_state = (uint64_t)strtoull(argv[idx++], NULL, 10);
    if (rng_state == 0) rng_state = 123456789ULL;
    const char *out_path = argv[idx++];

    // Row-reduce B over F_7 to find pivot cols and free cols
    int piv_col[2] = {-1, -1};
    int is_piv[6] = {0, 0, 0, 0, 0, 0};
    int r_done = 0;
    for (int c = 0; c < 6 && r_done < dimK; c++) {
        int piv = -1;
        for (int r = r_done; r < dimK; r++) {
            if (B[r][c] != 0) { piv = r; break; }
        }
        if (piv == -1) continue;
        if (piv != r_done) {
            for (int j = 0; j < 6; j++) {
                int t = B[r_done][j]; B[r_done][j] = B[piv][j]; B[piv][j] = t;
            }
        }
        int inv = inv7(B[r_done][c]);
        for (int j = 0; j < 6; j++) B[r_done][j] = mod7(B[r_done][j] * inv);
        for (int r = 0; r < dimK; r++) {
            if (r != r_done && B[r][c] != 0) {
                int f = B[r][c];
                for (int j = 0; j < 6; j++) B[r][j] = mod7(B[r][j] - f * B[r_done][j]);
            }
        }
        piv_col[r_done] = c;
        is_piv[c] = 1;
        r_done++;
    }
    if (r_done != dimK) {
        fprintf(stderr, "Basis not full rank!\n");
        return 2;
    }

    int nfree = 6 - dimK;
    int free_col[6];
    int nf = 0;
    for (int c = 0; c < 6; c++) if (!is_piv[c]) free_col[nf++] = c;
    int N = pow7[nfree];
    int Ksz = pow7[dimK];

    // Verify K itself is an independent set in C_7^6
    for (int t = 1; t < Ksz; t++) {
        int coef[2] = {t % 7, (t / 7) % 7};
        int all_small = 1;
        for (int j = 0; j < 6; j++) {
            int val = 0;
            for (int r = 0; r < dimK; r++) val += coef[r] * B[r][j];
            val = mod7(val);
            if (!(val == 0 || val == 1 || val == 6)) { all_small = 0; break; }
        }
        if (all_small) {
            printf("INVALID_K\n");
            return 0;
        }
    }

    // Build unique nonzero neighbor shifts in quotient coordinates (free_col)
    uint8_t *seen = calloc(N, 1);
    int *shifts = malloc(729 * sizeof(int));
    int deg = 0;
    int s[6];
    for (s[0] = -1; s[0] <= 1; s[0]++)
    for (s[1] = -1; s[1] <= 1; s[1]++)
    for (s[2] = -1; s[2] <= 1; s[2]++)
    for (s[3] = -1; s[3] <= 1; s[3]++)
    for (s[4] = -1; s[4] <= 1; s[4]++)
    for (s[5] = -1; s[5] <= 1; s[5]++) {
        int v[6];
        for (int j = 0; j < 6; j++) v[j] = mod7(s[j]);
        for (int r = 0; r < dimK; r++) {
            int f = v[piv_col[r]];
            if (f) {
                for (int j = 0; j < 6; j++) v[j] = mod7(v[j] - f * B[r][j]);
            }
        }
        int id = 0;
        for (int k = 0; k < nfree; k++) id = id * 7 + v[free_col[k]];
        if (id != 0 && !seen[id]) {
            seen[id] = 1;
            shifts[deg++] = id;
        }
    }
    free(seen);

    // Precompute CSR adjacency list (shifts added coordinatewise mod 7)
    int *shift_coords = malloc(deg * nfree * sizeof(int));
    for (int e = 0; e < deg; e++) {
        int x = shifts[e];
        for (int k = nfree - 1; k >= 0; k--) {
            shift_coords[e * nfree + k] = x % 7;
            x /= 7;
        }
    }
    int *adj = malloc((size_t)N * deg * sizeof(int));
    int coord[6];
    for (int u = 0; u < N; u++) {
        int x = u;
        for (int k = nfree - 1; k >= 0; k--) { coord[k] = x % 7; x /= 7; }
        int *row = adj + (size_t)u * deg;
        for (int e = 0; e < deg; e++) {
            int id = 0;
            const int *sc = shift_coords + e * nfree;
            for (int k = 0; k < nfree; k++) {
                int z = coord[k] + sc[k];
                if (z >= 7) z -= 7;
                id = id * 7 + z;
            }
            row[e] = id;
        }
    }
    free(shift_coords);
    free(shifts);

    // Solver arrays
    uint8_t *inS = calloc(N, 1);
    uint16_t *cnt = calloc(N, sizeof(uint16_t));
    int *Slist = malloc(N * sizeof(int));
    int *pos = malloc(N * sizeof(int));
    int *free_list = malloc(N * sizeof(int));
    int *bestS = malloc(N * sizeof(int));
    int bestM = 0;

    // 1-swap / SA using conflict-free set + soft-conflict phase (penalty on conflicts!)
    // Actually penalizing conflicts (standard dynamic local search / SA on independent sets)
    // is MUCH stronger than staying strictly feasible!
    // State: arbitrary subset S, minimize E = num_conflicts * lam - |S|
    // Maintain cnt[u] = number of neighbors of u in S.
    // Adding u changes conflicts by +cnt[u], size by +1.
    // Removing u changes conflicts by -cnt[u], size by -1.
    for (int rs = 0; rs < restarts; rs++) {
        memset(inS, 0, N);
        memset(cnt, 0, N * sizeof(uint16_t));
        int M = 0;
        int nconf = 0;
        // Random greedy initial feasible solution
        int *order = malloc(N * sizeof(int));
        for (int i = 0; i < N; i++) order[i] = i;
        for (int i = N - 1; i > 0; i--) {
            int j = (int)(xorshift64() % (uint64_t)(i + 1));
            int t = order[i]; order[i] = order[j]; order[j] = t;
        }
        for (int i = 0; i < N; i++) {
            int u = order[i];
            if (cnt[u] == 0) {
                inS[u] = 1;
                pos[u] = M;
                Slist[M++] = u;
                const int *row = adj + (size_t)u * deg;
                for (int e = 0; e < deg; e++) cnt[row[e]]++;
            }
        }
        free(order);
        if (M > bestM) {
            bestM = M;
            memcpy(bestS, Slist, M * sizeof(int));
        }

        // Fast SA with soft conflicts: delta_E = pen * delta_conf - delta_M
        // Start with moderate pen so moves cross barriers, anneal T and ramp pen
        double T_start = 1.6, T_end = 0.08;
        double log_ratio = log(T_end / T_start);
        for (long it = 0; it < iters; it++) {
            double prog = (double)it / (double)iters;
            double T = T_start * exp(log_ratio * prog);
            double pen = 1.35 + 2.5 * prog; // >= 3.85 at end forces conflicts -> 0

            // Choose move: 50% try add random vertex (biased to low cnt by best-of-2), 50% remove from S
            int rmove = (int)(xorshift64() & 1);
            if (rmove == 0 || M == 0) {
                // Best-of-3 candidate sampling for faster convergence
                int u = (int)(xorshift64() % (uint64_t)N);
                if (inS[u]) continue;
                int c0 = cnt[u];
                if (c0 > 1) {
                    int u2 = (int)(xorshift64() % (uint64_t)N);
                    if (!inS[u2] && cnt[u2] < c0) { u = u2; c0 = cnt[u2]; }
                }
                if (c0 > 1) {
                    int u3 = (int)(xorshift64() % (uint64_t)N);
                    if (!inS[u3] && cnt[u3] < c0) { u = u3; c0 = cnt[u3]; }
                }
                double dE = pen * (double)c0 - 1.0;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    inS[u] = 1;
                    pos[u] = M;
                    Slist[M++] = u;
                    nconf += c0;
                    const int *row = adj + (size_t)u * deg;
                    for (int e = 0; e < deg; e++) cnt[row[e]]++;
                }
            } else {
                // Pick a vertex in S (bias toward conflicted vertices when nconf > 0)
                int u;
                if (nconf > 0 && (xorshift64() & 3) != 0) {
                    u = Slist[xorshift64() % (uint64_t)M];
                    if (cnt[u] == 0) {
                        int u2 = Slist[xorshift64() % (uint64_t)M];
                        if (cnt[u2] > cnt[u]) u = u2;
                    }
                } else {
                    u = Slist[xorshift64() % (uint64_t)M];
                }
                int c0 = cnt[u];
                double dE = 1.0 - pen * (double)c0;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    inS[u] = 0;
                    int p = pos[u];
                    int last = Slist[--M];
                    Slist[p] = last;
                    pos[last] = p;
                    nconf -= c0;
                    const int *row = adj + (size_t)u * deg;
                    for (int e = 0; e < deg; e++) cnt[row[e]]--;
                }
            }
            if (nconf == 0 && M > bestM) {
                bestM = M;
                memcpy(bestS, Slist, M * sizeof(int));
            }
        }
        // Final greedy repair: remove highest-conflict vertices until nconf == 0, then greedily add free ones
        while (nconf > 0 && M > 0) {
            int worst_u = -1, worst_c = -1;
            for (int i = 0; i < M; i++) {
                int u = Slist[i];
                if (cnt[u] > worst_c) { worst_c = cnt[u]; worst_u = u; }
            }
            inS[worst_u] = 0;
            int p = pos[worst_u];
            int last = Slist[--M];
            Slist[p] = last;
            pos[last] = p;
            nconf -= worst_c;
            const int *row = adj + (size_t)worst_u * deg;
            for (int e = 0; e < deg; e++) cnt[row[e]]--;
        }
        for (int u = 0; u < N; u++) {
            if (!inS[u] && cnt[u] == 0) {
                inS[u] = 1;
                pos[u] = M;
                Slist[M++] = u;
                const int *row = adj + (size_t)u * deg;
                for (int e = 0; e < deg; e++) cnt[row[e]]++;
            }
        }
        // 1-out, 2-in greedy polish
        int improved = 1;
        while (improved) {
            improved = 0;
            for (int i = 0; i < M; i++) {
                int u = Slist[i];
                // find all vertices with cnt == 1 that are neighbors of u
                const int *row = adj + (size_t)u * deg;
                int nf2 = 0;
                for (int e = 0; e < deg; e++) {
                    int w = row[e];
                    if (!inS[w] && cnt[w] == 1) free_list[nf2++] = w;
                }
                if (nf2 < 2) continue;
                // temporarily remove u and check if any two in free_list are non-adjacent
                // mark neighbors of first via small check
                int found_a = -1, found_b = -1;
                // quick check: temporarily decrement cnt of u's neighbors
                for (int e = 0; e < deg; e++) cnt[row[e]]--;
                inS[u] = 0;
                for (int a = 0; a < nf2 && found_a < 0; a++) {
                    int wa = free_list[a];
                    const int *ra = adj + (size_t)wa * deg;
                    for (int e = 0; e < deg; e++) cnt[ra[e]]++;
                    for (int b = a + 1; b < nf2; b++) {
                        int wb = free_list[b];
                        if (cnt[wb] == 0) { found_a = wa; found_b = wb; break; }
                    }
                    for (int e = 0; e < deg; e++) cnt[ra[e]]--;
                }
                if (found_a >= 0) {
                    int p = pos[u];
                    int last = Slist[--M];
                    Slist[p] = last;
                    pos[last] = p;
                    inS[found_a] = 1; pos[found_a] = M; Slist[M++] = found_a;
                    const int *ra = adj + (size_t)found_a * deg;
                    for (int e = 0; e < deg; e++) cnt[ra[e]]++;
                    inS[found_b] = 1; pos[found_b] = M; Slist[M++] = found_b;
                    const int *rb = adj + (size_t)found_b * deg;
                    for (int e = 0; e < deg; e++) cnt[rb[e]]++;
                    // greedily add any other free
                    for (int a = 0; a < nf2; a++) {
                        int w = free_list[a];
                        if (!inS[w] && cnt[w] == 0) {
                            inS[w] = 1; pos[w] = M; Slist[M++] = w;
                            const int *rw = adj + (size_t)w * deg;
                            for (int e = 0; e < deg; e++) cnt[rw[e]]++;
                        }
                    }
                    improved = 1;
                    break;
                } else {
                    inS[u] = 1;
                    for (int e = 0; e < deg; e++) cnt[row[e]]++;
                }
            }
        }
        if (M > bestM) {
            bestM = M;
            memcpy(bestS, Slist, M * sizeof(int));
        }
    }

    // Verify exact zero conflict in quotient
    memset(inS, 0, N);
    for (int i = 0; i < bestM; i++) inS[bestS[i]] = 1;
    for (int i = 0; i < bestM; i++) {
        int u = bestS[i];
        const int *row = adj + (size_t)u * deg;
        for (int e = 0; e < deg; e++) {
            if (inS[row[e]]) {
                fprintf(stderr, "ERROR: conflict detected in bestS!\n");
                return 3;
            }
        }
    }

    printf("RESULT dimK=%d N=%d deg=%d best_S=%d lifted_M=%d\n", dimK, N, deg, bestM, bestM * Ksz);

    if (strcmp(out_path, "-") != 0) {
        FILE *fp = fopen(out_path, "w");
        if (!fp) { perror("fopen"); return 4; }
        for (int i = 0; i < bestM; i++) {
            int u = bestS[i];
            int base[6] = {0, 0, 0, 0, 0, 0};
            int x = u;
            for (int k = nfree - 1; k >= 0; k--) {
                base[free_col[k]] = x % 7;
                x /= 7;
            }
            for (int t = 0; t < Ksz; t++) {
                int coef[2] = {t % 7, (t / 7) % 7};
                for (int j = 0; j < 6; j++) {
                    int val = base[j];
                    for (int r = 0; r < dimK; r++) val += coef[r] * B[r][j];
                    fprintf(fp, "%d%c", mod7(val), j == 5 ? '\n' : ' ');
                }
            }
        }
        fclose(fp);
    }

    free(adj);
    free(inS);
    free(cnt);
    free(Slist);
    free(pos);
    free(free_list);
    free(bestS);
    return 0;
}
