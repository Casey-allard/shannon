/*
 * lns_d6.c — High-speed multi-strategy CPU LNS/tabu/slice-release/swap-chain
 * solver for alpha(C_7^{\boxtimes 6}), seeded strictly from M=1109 witness.
 *
 * Strategies (selectable per thread):
 *   0: plateau_chain    — 1-out/1-in plateau walk + opportunistic add + exact 1-2/2-3 scan
 *   1: tabu_1110        — direct fixed-size M=1110 min-conflicts tabu search (GLS weights)
 *   2: lns_random_ball  — ruin-and-recreate (random k-out, L_inf ball, c<=2 cluster)
 *   3: slice_release    — 1/2/3-slice release on all 6 axes + tabu/GRASP cavity repack
 *   4: sa_dip_climb     — conflict-free SA allowing dips M=1109->1103..1108 & re-climbing
 *   5: ejection_1110    — targeted 1-conflict insertion + random-walk conflict chasing
 *
 * Compile: clang -O3 -Wall -Wextra -pthread lns_d6.c -o lns_d6 -lm
 * Run:     ./lns_d6 <witness_txt> <best_out_txt> <seconds> <threads> <seed>
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <pthread.h>

#define D 6
#define Q 7
#define N 117649   /* 7^6 */
#define MAX_CODE 2048

static const int STRIDE[D] = {16807, 2401, 343, 49, 7, 1};
static int COORDS[N][D];
static int WSTEP[D][Q][3];

/* Global init witness */
static int INIT_M = 0;
static int INIT_CODE[MAX_CODE];

/* Shared best state */
static pthread_mutex_t BEST_MTX = PTHREAD_MUTEX_INITIALIZER;
static int GLOBAL_BEST_M = 0;
static int GLOBAL_BEST_CODE[MAX_CODE];
static char BEST_OUT_PATH[1024];
static volatile int STOP_FLAG = 0;

/* Fast xorshift64* PRNG */
typedef struct { uint64_t s; } Rng;
static inline uint64_t rng_next(Rng *r) {
    uint64_t x = r->s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    r->s = x;
    return x * 2685821657736338717ULL;
}
static inline uint32_t rng_int(Rng *r, uint32_t bound) {
    return (uint32_t)(((uint64_t)(uint32_t)(rng_next(r) >> 32) * (uint64_t)bound) >> 32);
}
static inline double rng_d(Rng *r) {
    return (double)(rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static void init_tables(void) {
    for (int v = 0; v < N; v++) {
        int t = v;
        for (int a = D - 1; a >= 0; a--) {
            COORDS[v][a] = t % Q;
            t /= Q;
        }
    }
    for (int a = 0; a < D; a++) {
        for (int x = 0; x < Q; x++) {
            WSTEP[a][x][0] = ((x + Q - 1) % Q) * STRIDE[a];
            WSTEP[a][x][1] = x * STRIDE[a];
            WSTEP[a][x][2] = ((x + 1) % Q) * STRIDE[a];
        }
    }
}

static inline int pack_coords(const int c[D]) {
    return c[0]*16807 + c[1]*2401 + c[2]*343 + c[3]*49 + c[4]*7 + c[5];
}

static inline int is_adj_or_eq(int u, int v) {
    for (int a = 0; a < D; a++) {
        int df = COORDS[u][a] - COORDS[v][a];
        if (df < 0) df = -df;
        if (df > 3) df = Q - df;
        if (df > 1) return 0;
    }
    return 1;
}

static int verify_independent_set(const int *code, int M) {
    for (int i = 0; i < M; i++) {
        if (code[i] < 0 || code[i] >= N) return -1;
        for (int j = i + 1; j < M; j++) {
            if (is_adj_or_eq(code[i], code[j])) return -2;
        }
    }
    return 0;
}

/* Search state per thread (fits nicely in L2 cache!) */
typedef struct {
    uint8_t in_code[N];
    uint8_t cnt[N];          /* |{u in code : d_inf(u,v) <= 1}| */
    int code[MAX_CODE];
    int code_pos[N];
    int M;

    int c0[N];
    int c0_pos[N];
    int n_c0;

    int c1[N];
    int c1_pos[N];
    int n_c1;

    int total_conf;          /* sum_{u in code} (cnt[u] - 1) / 2 */

    /* Tabu / GLS arrays */
    uint32_t tabu_rem[N];
    uint32_t tabu_add[N];
    uint32_t pen[N];         /* small GLS penalty for conflicts */

    /* Cavity mask for slice release (1 = active/allowed, 0 = locked) */
    uint8_t use_mask;
    uint8_t mask[N];

    /* Stats */
    uint64_t adds;
    uint64_t rems;
    uint64_t swaps_1_1;
    uint64_t checks_2_3;
    uint64_t restarts;
    uint64_t iterations;
    int best_m;
    int best_min_conf_target;
    int min_conf_seen;
    int best_slice_gain;
    int max_1_swap_deg;

    /* Scratch */
    int owner_map[N];
    Rng rng;
} State;

static inline void c0_add(State *s, int v) {
    s->c0_pos[v] = s->n_c0;
    s->c0[s->n_c0++] = v;
}
static inline void c0_del(State *s, int v) {
    int p = s->c0_pos[v];
    int last = s->c0[--s->n_c0];
    s->c0[p] = last;
    s->c0_pos[last] = p;
    s->c0_pos[v] = -1;
}
static inline void c1_add(State *s, int v) {
    s->c1_pos[v] = s->n_c1;
    s->c1[s->n_c1++] = v;
}
static inline void c1_del(State *s, int v) {
    int p = s->c1_pos[v];
    int last = s->c1[--s->n_c1];
    s->c1[p] = last;
    s->c1_pos[last] = p;
    s->c1_pos[v] = -1;
}

static inline void state_clear(State *s) {
    memset(s->in_code, 0, sizeof(s->in_code));
    memset(s->cnt, 0, sizeof(s->cnt));
    memset(s->code_pos, -1, sizeof(s->code_pos));
    memset(s->c1_pos, -1, sizeof(s->c1_pos));
    s->M = 0;
    s->n_c0 = 0;
    s->n_c1 = 0;
    s->total_conf = 0;
    s->use_mask = 0;
    for (int v = 0; v < N; v++) {
        s->c0[v] = v;
        s->c0_pos[v] = v;
    }
    s->n_c0 = N;
}

static inline void state_add_v(State *s, int v) {
    s->in_code[v] = 1;
    s->code_pos[v] = s->M;
    s->code[s->M++] = v;
    s->total_conf += (int)s->cnt[v];  /* before incrementing closed ball */
    s->adds++;

    const int *c = COORDS[v];
    const int *w0 = WSTEP[0][c[0]];
    const int *w1 = WSTEP[1][c[1]];
    const int *w2 = WSTEP[2][c[2]];
    const int *w3 = WSTEP[3][c[3]];
    const int *w4 = WSTEP[4][c[4]];
    const int *w5 = WSTEP[5][c[5]];
    for (int i0 = 0; i0 < 3; i0++) {
        int b0 = w0[i0];
        for (int i1 = 0; i1 < 3; i1++) {
            int b1 = b0 + w1[i1];
            for (int i2 = 0; i2 < 3; i2++) {
                int b2 = b1 + w2[i2];
                for (int i3 = 0; i3 < 3; i3++) {
                    int b3 = b2 + w3[i3];
                    for (int i4 = 0; i4 < 3; i4++) {
                        int b4 = b3 + w4[i4];
                        for (int i5 = 0; i5 < 3; i5++) {
                            int p = b4 + w5[i5];
                            uint8_t old = s->cnt[p];
                            s->cnt[p] = old + 1;
                            if (old == 0) {
                                c0_del(s, p);
                                c1_add(s, p);
                            } else if (old == 1) {
                                c1_del(s, p);
                            }
                        }
                    }
                }
            }
        }
    }
}

static inline void state_rem_v(State *s, int v) {
    int pos = s->code_pos[v];
    int last = s->code[--s->M];
    s->code[pos] = last;
    s->code_pos[last] = pos;
    s->code_pos[v] = -1;
    s->in_code[v] = 0;
    s->total_conf -= ((int)s->cnt[v] - 1);
    s->rems++;

    const int *c = COORDS[v];
    const int *w0 = WSTEP[0][c[0]];
    const int *w1 = WSTEP[1][c[1]];
    const int *w2 = WSTEP[2][c[2]];
    const int *w3 = WSTEP[3][c[3]];
    const int *w4 = WSTEP[4][c[4]];
    const int *w5 = WSTEP[5][c[5]];
    for (int i0 = 0; i0 < 3; i0++) {
        int b0 = w0[i0];
        for (int i1 = 0; i1 < 3; i1++) {
            int b1 = b0 + w1[i1];
            for (int i2 = 0; i2 < 3; i2++) {
                int b2 = b1 + w2[i2];
                for (int i3 = 0; i3 < 3; i3++) {
                    int b3 = b2 + w3[i3];
                    for (int i4 = 0; i4 < 3; i4++) {
                        int b4 = b3 + w4[i4];
                        for (int i5 = 0; i5 < 3; i5++) {
                            int p = b4 + w5[i5];
                            uint8_t old = s->cnt[p];
                            s->cnt[p] = old - 1;
                            if (old == 1) {
                                c1_del(s, p);
                                c0_add(s, p);
                            } else if (old == 2) {
                                c1_add(s, p);
                            }
                        }
                    }
                }
            }
        }
    }
}

static void state_load_init(State *s) {
    state_clear(s);
    for (int i = 0; i < INIT_M; i++) {
        state_add_v(s, INIT_CODE[i]);
    }
}

static void state_copy(State *dst, const State *src) {
    memcpy(dst->in_code, src->in_code, sizeof(dst->in_code));
    memcpy(dst->cnt, src->cnt, sizeof(dst->cnt));
    memcpy(dst->code, src->code, src->M * sizeof(int));
    memcpy(dst->code_pos, src->code_pos, sizeof(dst->code_pos));
    dst->M = src->M;
    memcpy(dst->c0, src->c0, src->n_c0 * sizeof(int));
    memcpy(dst->c0_pos, src->c0_pos, sizeof(dst->c0_pos));
    dst->n_c0 = src->n_c0;
    memcpy(dst->c1, src->c1, src->n_c1 * sizeof(int));
    memcpy(dst->c1_pos, src->c1_pos, sizeof(dst->c1_pos));
    dst->n_c1 = src->n_c1;
    dst->total_conf = src->total_conf;
}

static void report_best(State *s, const char *strategy) {
    if (s->total_conf != 0) return;
    if (s->M > s->best_m) s->best_m = s->M;
    if (s->M <= GLOBAL_BEST_M) return;

    pthread_mutex_lock(&BEST_MTX);
    if (s->M > GLOBAL_BEST_M) {
        int rc = verify_independent_set(s->code, s->M);
        if (rc == 0) {
            GLOBAL_BEST_M = s->M;
            memcpy(GLOBAL_BEST_CODE, s->code, s->M * sizeof(int));
            FILE *fp = fopen(BEST_OUT_PATH, "w");
            if (fp) {
                for (int i = 0; i < s->M; i++) {
                    const int *c = COORDS[s->code[i]];
                    fprintf(fp, "%d %d %d %d %d %d\n", c[0], c[1], c[2], c[3], c[4], c[5]);
                }
                fclose(fp);
            }
            fprintf(stdout, "[NEW RECORD] M=%d conflicts=0 strategy=%s verified=OK\n", s->M, strategy);
            fflush(stdout);
        } else {
            fprintf(stderr, "[ERROR] verification failed rc=%d M=%d\n", rc, s->M);
            fflush(stderr);
        }
    }
    pthread_mutex_unlock(&BEST_MTX);
}

/* Greedy pack all currently free (c0) vertices in random order */
static inline void greedy_pack_random(State *s, const char *strat) {
    while (s->n_c0 > 0) {
        int v = s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)];
        state_add_v(s, v);
    }
    if (s->total_conf == 0 && s->M > GLOBAL_BEST_M) report_best(s, strat);
}

/* Greedy pack using mask (for slice release) */
static inline void greedy_pack_masked(State *s) {
    int tries = 0;
    while (s->n_c0 > 0 && tries < s->n_c0 * 2 + 64) {
        int pick = -1;
        /* Sample up to 16 random c0 vertices, prefer masked */
        for (int t = 0; t < 16; t++) {
            int cand = s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)];
            if (s->mask[cand]) { pick = cand; break; }
        }
        if (pick < 0) {
            /* Full scan */
            for (int i = 0; i < s->n_c0; i++) {
                if (s->mask[s->c0[i]]) { pick = s->c0[i]; break; }
            }
            if (pick < 0) break;
        }
        state_add_v(s, pick);
        tries = 0;
    }
}

/* Collect unique owner of a c1 non-code vertex */
static inline int find_unique_owner(const State *s, int v) {
    const int *c = COORDS[v];
    const int *w0 = WSTEP[0][c[0]];
    const int *w1 = WSTEP[1][c[1]];
    const int *w2 = WSTEP[2][c[2]];
    const int *w3 = WSTEP[3][c[3]];
    const int *w4 = WSTEP[4][c[4]];
    const int *w5 = WSTEP[5][c[5]];
    for (int i0 = 0; i0 < 3; i0++) {
        int b0 = w0[i0];
        for (int i1 = 0; i1 < 3; i1++) {
            int b1 = b0 + w1[i1];
            for (int i2 = 0; i2 < 3; i2++) {
                int b2 = b1 + w2[i2];
                for (int i3 = 0; i3 < 3; i3++) {
                    int b3 = b2 + w3[i3];
                    for (int i4 = 0; i4 < 3; i4++) {
                        int b4 = b3 + w4[i4];
                        for (int i5 = 0; i5 < 3; i5++) {
                            int p = b4 + w5[i5];
                            if (s->in_code[p]) return p;
                        }
                    }
                }
            }
        }
    }
    return -1;
}

/* Find both owners of a c2 non-code vertex */
static inline int find_two_owners(const State *s, int v, int *o1, int *o2) {
    int found = 0;
    const int *c = COORDS[v];
    const int *w0 = WSTEP[0][c[0]];
    const int *w1 = WSTEP[1][c[1]];
    const int *w2 = WSTEP[2][c[2]];
    const int *w3 = WSTEP[3][c[3]];
    const int *w4 = WSTEP[4][c[4]];
    const int *w5 = WSTEP[5][c[5]];
    for (int i0 = 0; i0 < 3; i0++) {
        int b0 = w0[i0];
        for (int i1 = 0; i1 < 3; i1++) {
            int b1 = b0 + w1[i1];
            for (int i2 = 0; i2 < 3; i2++) {
                int b2 = b1 + w2[i2];
                for (int i3 = 0; i3 < 3; i3++) {
                    int b3 = b2 + w3[i3];
                    for (int i4 = 0; i4 < 3; i4++) {
                        int b4 = b3 + w4[i4];
                        for (int i5 = 0; i5 < 3; i5++) {
                            int p = b4 + w5[i5];
                            if (s->in_code[p]) {
                                if (found == 0) *o1 = p;
                                else if (found == 1) { *o2 = p; return 2; }
                                found++;
                            }
                        }
                    }
                }
            }
        }
    }
    return found;
}

/* Collect all owners of a vertex v (returns count) */
static inline int __attribute__((unused)) find_all_owners(const State *s, int v, int *out, int max_out) {
    int found = 0;
    const int *c = COORDS[v];
    const int *w0 = WSTEP[0][c[0]];
    const int *w1 = WSTEP[1][c[1]];
    const int *w2 = WSTEP[2][c[2]];
    const int *w3 = WSTEP[3][c[3]];
    const int *w4 = WSTEP[4][c[4]];
    const int *w5 = WSTEP[5][c[5]];
    for (int i0 = 0; i0 < 3; i0++) {
        int b0 = w0[i0];
        for (int i1 = 0; i1 < 3; i1++) {
            int b1 = b0 + w1[i1];
            for (int i2 = 0; i2 < 3; i2++) {
                int b2 = b1 + w2[i2];
                for (int i3 = 0; i3 < 3; i3++) {
                    int b3 = b2 + w3[i3];
                    for (int i4 = 0; i4 < 3; i4++) {
                        int b4 = b3 + w4[i4];
                        for (int i5 = 0; i5 < 3; i5++) {
                            int p = b4 + w5[i5];
                            if (s->in_code[p]) {
                                if (found < max_out) out[found] = p;
                                found++;
                            }
                        }
                    }
                }
            }
        }
    }
    return found;
}

/* Exact 1-out/2-in and quick 2-out/3-in scan on current conflict-free State.
 * Returns 1 if an improving move was applied (M increased!). */
static int exact_1_2_and_2_3_improve(State *s, const char *strat) {
    s->checks_2_3++;
    /* Build quick lists of c1 vertices per owner */
    int c1_non[4096];
    int n1 = 0;
    int ow1[4096];
    for (int i = 0; i < s->n_c1 && n1 < 4096; i++) {
        int v = s->c1[i];
        if (!s->in_code[v]) {
            c1_non[n1] = v;
            ow1[n1] = find_unique_owner(s, v);
            n1++;
        }
    }
    /* Check 1-out/2-in directly */
    for (int i = 0; i < n1; i++) {
        for (int j = i + 1; j < n1; j++) {
            if (ow1[i] == ow1[j] && !is_adj_or_eq(c1_non[i], c1_non[j])) {
                state_rem_v(s, ow1[i]);
                state_add_v(s, c1_non[i]);
                state_add_v(s, c1_non[j]);
                greedy_pack_random(s, strat);
                return 1;
            }
        }
    }
    /* Quick 2-out/3-in via scanning c2 non-code vertices */
    for (int v = 0; v < N; v++) {
        if (s->cnt[v] == 2 && !s->in_code[v]) {
            int u, w;
            if (find_two_owners(s, v, &u, &w) == 2) {
                state_rem_v(s, u);
                state_rem_v(s, w);
                /* After removing u, w, v is free. Check if c0 has an IS of size >= 3! */
                if (s->n_c0 >= 3) {
                    int pool[64];
                    int np = s->n_c0 < 64 ? s->n_c0 : 64;
                    for (int k = 0; k < np; k++) pool[k] = s->c0[k];
                    for (int a = 0; a < np; a++) {
                        for (int b = a + 1; b < np; b++) {
                            if (is_adj_or_eq(pool[a], pool[b])) continue;
                            for (int c = b + 1; c < np; c++) {
                                if (!is_adj_or_eq(pool[a], pool[c]) && !is_adj_or_eq(pool[b], pool[c])) {
                                    state_add_v(s, pool[a]);
                                    state_add_v(s, pool[b]);
                                    state_add_v(s, pool[c]);
                                    greedy_pack_random(s, strat);
                                    return 1;
                                }
                            }
                        }
                    }
                }
                state_add_v(s, u);
                state_add_v(s, w);
            }
        }
    }
    return 0;
}

/* Fast single random 1-out/1-in plateau move (returns 1 if performed) */
static inline int do_random_1_swap(State *s, int check_tabu, uint32_t iter, int tenure) {
    /* Pick a random non-code c1 vertex */
    int tries = 0;
    while (tries < 64) {
        if (s->n_c1 <= s->M) return 0;
        int v = s->c1[rng_int(&s->rng, (uint32_t)s->n_c1)];
        if (s->in_code[v]) { tries++; continue; }
        if (check_tabu && s->tabu_add[v] > iter) { tries++; continue; }
        int u = find_unique_owner(s, v);
        if (u < 0) { tries++; continue; }
        if (check_tabu && s->tabu_rem[u] > iter) { tries++; continue; }
        state_rem_v(s, u);
        state_add_v(s, v);
        s->swaps_1_1++;
        if (check_tabu) {
            s->tabu_rem[v] = iter + (uint32_t)tenure;
            s->tabu_add[u] = iter + (uint32_t)tenure;
        }
        return 1;
    }
    return 0;
}

/* Worker 0: Plateau 1-swap + 2-out/2-in + periodic exact 1-2/2-3 scan */
static void run_plateau_chain(State *s, int tid) {
    state_load_init(s);
    memset(s->tabu_add, 0, sizeof(s->tabu_add));
    memset(s->tabu_rem, 0, sizeof(s->tabu_rem));
    uint32_t iter = 0;
    int drift_limit = (tid % 2 == 0) ? 2000 : 100000;
    int since_reset = 0;
    while (!STOP_FLAG) {
        iter++;
        s->iterations++;
        since_reset++;
        if (s->n_c0 > 0) {
            greedy_pack_random(s, "plateau_chain");
            if (s->M >= 1110) report_best(s, "plateau_chain");
        }
        int tenure = 8 + (int)rng_int(&s->rng, 25);
        int ok = do_random_1_swap(s, 1, iter, tenure);
        if (!ok) {
            /* Try untabu swap */
            if (!do_random_1_swap(s, 0, iter, 0)) {
                /* 2-out/2-in kick: pick two nearby codewords via c2 vertex */
                int kicked = 0;
                for (int t = 0; t < 200; t++) {
                    int v = rng_int(&s->rng, N);
                    if (s->cnt[v] == 2 && !s->in_code[v]) {
                        int u, w;
                        if (find_two_owners(s, v, &u, &w) == 2) {
                            state_rem_v(s, u);
                            state_rem_v(s, w);
                            state_add_v(s, v);
                            greedy_pack_random(s, "plateau_chain");
                            kicked = 1;
                            break;
                        }
                    }
                }
                if (!kicked) {
                    state_load_init(s);
                    s->restarts++;
                    since_reset = 0;
                }
            }
        }
        if (s->n_c0 > 0) {
            greedy_pack_random(s, "plateau_chain");
            if (s->M >= 1110) report_best(s, "plateau_chain");
        }
        if (iter % 1500 == 0 && s->M >= INIT_M && s->total_conf == 0) {
            exact_1_2_and_2_3_improve(s, "plateau_chain");
        }
        if (s->M < INIT_M) {
            /* Re-climb with quick random swaps */
            for (int r = 0; r < 40 && s->M < INIT_M; r++) {
                do_random_1_swap(s, 0, iter, 0);
                greedy_pack_random(s, "plateau_chain");
            }
            if (s->M < INIT_M) {
                state_load_init(s);
                s->restarts++;
                since_reset = 0;
            }
        }
        if (since_reset >= drift_limit) {
            state_load_init(s);
            s->restarts++;
            since_reset = 0;
        }
    }
}

/* Worker 1: Direct fixed-size M=1110 min-conflicts tabu search with GLS weights */
static void run_tabu_1110(State *s, int tid) {
    int target_M = INIT_M + 1;
    s->min_conf_seen = 999999;
    s->best_min_conf_target = target_M;
    uint32_t iter = 0;
    int stagnant = 0;
    int use_gls = (tid % 2 == 1);
    int restart_len = 25000 + (tid % 3) * 25000;

    while (!STOP_FLAG) {
        /* Start from INIT_M (1109), optionally drift briefly via plateau swaps */
        state_load_init(s);
        memset(s->tabu_add, 0, sizeof(s->tabu_add));
        memset(s->tabu_rem, 0, sizeof(s->tabu_rem));
        memset(s->pen, 0, sizeof(s->pen));
        s->restarts++;
        int pre_swaps = (int)rng_int(&s->rng, 250);
        for (int k = 0; k < pre_swaps; k++) {
            do_random_1_swap(s, 0, 0, 0);
            if (s->n_c0 > 0) greedy_pack_random(s, "tabu_1110");
        }
        /* Insert extra vertex/vertices to reach target_M */
        while (s->M < target_M) {
            if (s->n_c0 > 0) {
                int v = s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)];
                state_add_v(s, v);
            } else if (s->n_c1 > s->M) {
                int v = -1;
                for (int t = 0; t < 200; t++) {
                    int cand = s->c1[rng_int(&s->rng, (uint32_t)s->n_c1)];
                    if (!s->in_code[cand]) { v = cand; break; }
                }
                if (v < 0) v = rng_int(&s->rng, N);
                if (!s->in_code[v]) state_add_v(s, v);
            } else {
                int v = rng_int(&s->rng, N);
                if (!s->in_code[v]) state_add_v(s, v);
            }
        }
        if (s->total_conf == 0) {
            report_best(s, "tabu_1110");
            target_M = s->M + 1;
            continue;
        }
        stagnant = 0;
        int local_best_conf = s->total_conf;

        for (int step = 0; step < restart_len && !STOP_FLAG; step++) {
            iter++;
            s->iterations++;
            if (s->total_conf < s->min_conf_seen) s->min_conf_seen = s->total_conf;
            if (s->total_conf < local_best_conf) {
                local_best_conf = s->total_conf;
                stagnant = 0;
            } else {
                stagnant++;
            }

            /* Collect conflicted codewords */
            int conf_u[128];
            int nc = 0;
            int best_score_u = -1;
            for (int i = 0; i < s->M; i++) {
                int u = s->code[i];
                int cu = (int)s->cnt[u] - 1;
                if (cu > 0) {
                    if (nc < 128) conf_u[nc++] = u;
                    if (cu > best_score_u) best_score_u = cu;
                }
            }
            if (nc == 0) {
                report_best(s, "tabu_1110");
                target_M = s->M + 1;
                break;
            }

            /* Pick a conflicted codeword u to remove */
            int u = -1;
            for (int t = 0; t < 16; t++) {
                int cand = conf_u[rng_int(&s->rng, (uint32_t)nc)];
                if (s->tabu_rem[cand] <= iter || (int)s->cnt[cand] - 1 == best_score_u) {
                    u = cand;
                    break;
                }
            }
            if (u < 0) u = conf_u[rng_int(&s->rng, (uint32_t)nc)];

            int old_conf = s->total_conf;
            state_rem_v(s, u);

            /* Now pick best v to add (prefer c0, then c1, else random low-cnt) */
            int best_v = -1;
            int best_val = 1000000000;
            int best_ties = 0;

            /* First check c0 (always gives delta = 0!) */
            if (s->n_c0 > 0) {
                int sample = s->n_c0 < 48 ? s->n_c0 : 48;
                for (int t = 0; t < sample; t++) {
                    int v = (s->n_c0 <= 48) ? s->c0[t] : s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)];
                    if (v == u) continue;
                    int is_tabu = (s->tabu_add[v] > iter);
                    /* Aspiration: if adding v gives total_conf == 0, ALWAYS accept! */
                    if (s->total_conf == 0) {
                        best_v = v;
                        best_val = -1000000;
                        break;
                    }
                    if (is_tabu && s->total_conf >= old_conf) continue;
                    int val = use_gls ? (int)s->pen[v] : 0;
                    if (val < best_val) { best_val = val; best_v = v; best_ties = 1; }
                    else if (val == best_val && rng_int(&s->rng, (uint32_t)(++best_ties)) == 0) best_v = v;
                }
            }
            /* If no good c0 found, check c1 (gives +1 conflict!) */
            if (best_v < 0) {
                int sample = 64;
                for (int t = 0; t < sample; t++) {
                    if (s->n_c1 <= s->M) break;
                    int v = s->c1[rng_int(&s->rng, (uint32_t)s->n_c1)];
                    if (s->in_code[v] || v == u) continue;
                    int is_tabu = (s->tabu_add[v] > iter);
                    if (is_tabu && (s->total_conf + 1) >= old_conf) continue;
                    int val = 1000 + (use_gls ? (int)s->pen[v] : 0);
                    if (val < best_val) { best_val = val; best_v = v; best_ties = 1; }
                    else if (val == best_val && rng_int(&s->rng, (uint32_t)(++best_ties)) == 0) best_v = v;
                }
            }
            /* Fallback: scan random vertices */
            if (best_v < 0) {
                for (int t = 0; t < 128; t++) {
                    int v = rng_int(&s->rng, N);
                    if (s->in_code[v] || v == u) continue;
                    int val = (int)s->cnt[v] * 1000 + (use_gls ? (int)s->pen[v] : 0);
                    if (val < best_val) { best_val = val; best_v = v; best_ties = 1; }
                    else if (val == best_val && rng_int(&s->rng, (uint32_t)(++best_ties)) == 0) best_v = v;
                }
            }
            if (best_v < 0) best_v = u;
            state_add_v(s, best_v);
            s->swaps_1_1++;

            int tenure = 7 + (int)rng_int(&s->rng, 22);
            s->tabu_add[u] = iter + (uint32_t)tenure;
            s->tabu_rem[best_v] = iter + (uint32_t)(tenure / 2 + 2);

            if (s->total_conf == 0) {
                report_best(s, "tabu_1110");
                target_M = s->M + 1;
                break;
            }
            /* GLS penalty bump on remaining conflicts */
            if (use_gls && stagnant > 0 && (stagnant % 40 == 0)) {
                for (int i = 0; i < nc; i++) s->pen[conf_u[i]]++;
            }
            /* Random ejection kick if stagnant */
            if (stagnant >= 4000) {
                stagnant = 0;
                for (int k = 0; k < 5; k++) {
                    int ru = s->code[rng_int(&s->rng, (uint32_t)s->M)];
                    state_rem_v(s, ru);
                }
                while (s->M < target_M) {
                    if (s->n_c0 > 0) {
                        state_add_v(s, s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)]);
                    } else if (s->n_c1 > s->M) {
                        int rv = s->c1[rng_int(&s->rng, (uint32_t)s->n_c1)];
                        if (!s->in_code[rv]) state_add_v(s, rv);
                    } else {
                        int rv = rng_int(&s->rng, N);
                        if (!s->in_code[rv]) state_add_v(s, rv);
                    }
                }
            }
        }
    }
}

/* Worker 2: Ruin-and-Recreate LNS (random k-out, L_inf ball, c<=2 cluster) */
static void run_lns_ruin_recreate(State *s, int tid) {
    State *best_local = (State *)malloc(sizeof(State));
    state_load_init(s);
    state_copy(best_local, s);
    int stagnant = 0;
    (void)tid;

    while (!STOP_FLAG) {
        s->iterations++;
        s->restarts++;

        /* Copy from best_local (so we accumulate plateau drift as well!) */
        state_copy(s, best_local);

        /* Choose destroy operator */
        int op = (int)rng_int(&s->rng, 3);
        int rem_list[128];
        int nr = 0;

        if (op == 0) {
            /* Random k-out destroy */
            int k = 4 + (int)rng_int(&s->rng, 25);
            for (int i = 0; i < k && s->M > 0; i++) {
                int u = s->code[rng_int(&s->rng, (uint32_t)s->M)];
                state_rem_v(s, u);
                if (nr < 128) rem_list[nr++] = u;
            }
        } else if (op == 1) {
            /* L_inf ball destroy of radius 2 or 3 around a random codeword */
            int center = s->code[rng_int(&s->rng, (uint32_t)s->M)];
            int rad = 2 + (int)rng_int(&s->rng, 2);
            for (int i = s->M - 1; i >= 0 && nr < 90; i--) {
                int u = s->code[i];
                int md = 0;
                for (int a = 0; a < D; a++) {
                    int df = COORDS[u][a] - COORDS[center][a];
                    if (df < 0) df = -df;
                    if (df > 3) df = Q - df;
                    if (df > md) md = df;
                }
                if (md <= rad) {
                    state_rem_v(s, u);
                    rem_list[nr++] = u;
                }
            }
        } else {
            /* c<=2 hotspot cluster destroy: pick a c2 non-code vertex, remove its owners + nearby */
            int seed_v = -1;
            for (int t = 0; t < 200; t++) {
                int v = rng_int(&s->rng, N);
                if (s->cnt[v] == 2 && !s->in_code[v]) { seed_v = v; break; }
            }
            if (seed_v < 0) seed_v = s->code[rng_int(&s->rng, (uint32_t)s->M)];
            int target_k = 6 + (int)rng_int(&s->rng, 20);
            /* Remove codewords within L_inf <= 2 of seed_v */
            for (int i = s->M - 1; i >= 0 && nr < target_k; i--) {
                int u = s->code[i];
                int md = 0;
                for (int a = 0; a < D; a++) {
                    int df = COORDS[u][a] - COORDS[seed_v][a];
                    if (df < 0) df = -df;
                    if (df > 3) df = Q - df;
                    if (df > md) md = df;
                }
                if (md <= 2) {
                    state_rem_v(s, u);
                    rem_list[nr++] = u;
                }
            }
            /* Expand to target_k using random codewords */
            while (nr < target_k && s->M > 0) {
                int u = s->code[rng_int(&s->rng, (uint32_t)s->M)];
                state_rem_v(s, u);
                rem_list[nr++] = u;
            }
        }

        /* Recreate: randomized greedy avoiding some old vertices initially */
        int pack_steps = 0;
        while (s->n_c0 > 0) {
            int pick = s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)];
            /* Slightly bias away from immediately re-adding removed vertices */
            if (pack_steps < nr) {
                int retry = 0;
                while (retry < 3) {
                    int was_rem = 0;
                    for (int j = 0; j < nr; j++) if (rem_list[j] == pick) { was_rem = 1; break; }
                    if (!was_rem) break;
                    pick = s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)];
                    retry++;
                }
            }
            state_add_v(s, pick);
            pack_steps++;
        }

        /* Local polish: 1-out/1-in swaps + opportunistic greedy add */
        for (int p = 0; p < 120; p++) {
            if (s->n_c0 > 0) greedy_pack_random(s, "lns_ruin_recreate");
            if (!do_random_1_swap(s, 0, 0, 0)) break;
        }
        if (s->n_c0 > 0) greedy_pack_random(s, "lns_ruin_recreate");

        if (s->M > best_local->M && s->total_conf == 0) {
            state_copy(best_local, s);
            report_best(s, "lns_ruin_recreate");
            stagnant = 0;
        } else if (s->M == best_local->M && s->total_conf == 0 && rng_d(&s->rng) < 0.35) {
            /* Accept equal-size diversified state to explore neighboring basins */
            state_copy(best_local, s);
            stagnant = 0;
        } else {
            stagnant++;
            if (stagnant > 400) {
                /* Restart from INIT_M occasionally */
                state_load_init(best_local);
                stagnant = 0;
            }
        }
    }
    free(best_local);
}

/* Worker 3: Slice release (1, 2, or 3 slices across ALL 6 axes) + cavity repack */
static void run_slice_release(State *s, int tid) {
    state_load_init(s);
    int best_gain = -999;
    (void)tid;

    while (!STOP_FLAG) {
        s->iterations++;
        s->restarts++;
        state_load_init(s);

        /* Optional small plateau drift before releasing slice */
        int drift = (int)rng_int(&s->rng, 120);
        for (int k = 0; k < drift; k++) {
            do_random_1_swap(s, 0, 0, 0);
            if (s->n_c0 > 0) greedy_pack_random(s, "slice_release");
        }
        int base_M = s->M;

        /* Pick axis and slice configuration */
        int ax = (int)rng_int(&s->rng, D);
        int mode = (int)rng_int(&s->rng, 4); /* 0: 1-slice, 1: 2-adj, 2: 2-gap2, 3: 3-adj */
        int s0 = (int)rng_int(&s->rng, Q);
        int allow[Q] = {0};
        allow[s0] = 1;
        if (mode == 1) allow[(s0 + 1) % Q] = 1;
        else if (mode == 2) allow[(s0 + 2) % Q] = 1;
        else if (mode == 3) { allow[(s0 + 1) % Q] = 1; allow[(s0 + 2) % Q] = 1; }

        /* Build cavity mask and remove all codewords in those slices */
        int removed = 0;
        for (int v = 0; v < N; v++) s->mask[v] = (uint8_t)allow[COORDS[v][ax]];
        for (int i = s->M - 1; i >= 0; i--) {
            int u = s->code[i];
            if (s->mask[u]) {
                state_rem_v(s, u);
                removed++;
            }
        }
        /* Multi-start conflict-free swap-and-pack inside the cavity */
        State *saved = (State *)malloc(sizeof(State));
        state_copy(saved, s);
        int best_repacked = 0;

        for (int rep = 0; rep < 25 && !STOP_FLAG; rep++) {
            state_copy(s, saved);
            greedy_pack_masked(s);
            /* Fast cavity 1-swap polish */
            for (int sw = 0; sw < 250; sw++) {
                if (s->n_c0 > 0) {
                    int add_v = -1;
                    for (int i = 0; i < s->n_c0; i++) {
                        if (s->mask[s->c0[i]]) { add_v = s->c0[i]; break; }
                    }
                    if (add_v >= 0) { state_add_v(s, add_v); continue; }
                }
                if (s->n_c1 <= s->M) break;
                int v = -1;
                for (int t = 0; t < 48; t++) {
                    int cand = s->c1[rng_int(&s->rng, (uint32_t)s->n_c1)];
                    if (!s->in_code[cand] && s->mask[cand]) { v = cand; break; }
                }
                if (v < 0) break;
                int u = find_unique_owner(s, v);
                if (u < 0 || !s->mask[u]) continue;
                state_rem_v(s, u);
                state_add_v(s, v);
                s->swaps_1_1++;
                greedy_pack_masked(s);
            }
            /* Also try greedy pack outside mask just in case! */
            if (s->n_c0 > 0) greedy_pack_random(s, "slice_release");
            int gain = s->M - base_M;
            if (gain > best_gain) best_gain = gain;
            if (s->M - (base_M - removed) > best_repacked) best_repacked = s->M - (base_M - removed);
            if (s->M > GLOBAL_BEST_M && s->total_conf == 0) {
                report_best(s, "slice_release");
            }
        }
        s->best_slice_gain = best_gain;
        free(saved);
    }
}

/* Worker 4: Conflict-free Simulated Annealing allowing temporary dips in M */
static void run_sa_dip_climb(State *s, int tid) {
    state_load_init(s);
    int min_M = INIT_M - 4 - (tid % 3) * 2; /* 1105, 1103, 1101 */
    double T_base = 0.25 + 0.15 * (tid % 3);
    int step = 0;

    while (!STOP_FLAG) {
        step++;
        s->iterations++;
        /* Always greedily add if free vertices exist! */
        if (s->n_c0 > 0) {
            greedy_pack_random(s, "sa_dip_climb");
            if (s->M > GLOBAL_BEST_M) report_best(s, "sa_dip_climb");
        }
        /* Mostly do 1-swap, occasionally drop 1 vertex (if M > min_M) */
        double r = rng_d(&s->rng);
        if (r < 0.08 && s->M > min_M) {
            int deficit = INIT_M - s->M;
            double prob = exp(-(double)(deficit + 1) / (T_base * 4.0));
            if (rng_d(&s->rng) < prob) {
                int u = s->code[rng_int(&s->rng, (uint32_t)s->M)];
                state_rem_v(s, u);
            }
        } else {
            do_random_1_swap(s, 0, 0, 0);
            if (s->n_c0 > 0) greedy_pack_random(s, "sa_dip_climb");
        }
        if (step % 50000 == 0 && s->M < INIT_M - 2) {
            state_load_init(s);
            s->restarts++;
        }
    }
}

typedef struct {
    int tid;
    int strategy;
    uint64_t seed;
    State *state;
} WorkerArg;

static void *worker_main(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    State *s = wa->state;
    memset(s, 0, sizeof(*s));
    s->rng.s = wa->seed ? wa->seed : 0x9e3779b97f4a7c15ULL;
    s->best_m = INIT_M;
    s->min_conf_seen = 999999;
    s->best_slice_gain = -999;

    switch (wa->strategy) {
        case 0: run_plateau_chain(s, wa->tid); break;
        case 1: run_tabu_1110(s, wa->tid); break;
        case 2: run_lns_ruin_recreate(s, wa->tid); break;
        case 3: run_slice_release(s, wa->tid); break;
        case 4: run_sa_dip_climb(s, wa->tid); break;
        default: run_tabu_1110(s, wa->tid); break;
    }
    return NULL;
}

static int load_witness(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) { perror("fopen"); return -1; }
    INIT_M = 0;
    int c[D];
    while (fscanf(fp, "%d %d %d %d %d %d", &c[0], &c[1], &c[2], &c[3], &c[4], &c[5]) == 6) {
        INIT_CODE[INIT_M++] = pack_coords(c);
        if (INIT_M >= MAX_CODE) { fclose(fp); return -2; }
    }
    fclose(fp);
    return verify_independent_set(INIT_CODE, INIT_M);
}

static void *timer_thread(void *arg) {
    int secs = *(int *)arg;
    struct timespec ts = { .tv_sec = secs, .tv_nsec = 0 };
    nanosleep(&ts, NULL);
    STOP_FLAG = 1;
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <witness_txt> <best_out_txt> <seconds> <threads> <seed>\n", argv[0]);
        return 1;
    }
    const char *in_path = argv[1];
    strncpy(BEST_OUT_PATH, argv[2], sizeof(BEST_OUT_PATH) - 1);
    int secs = atoi(argv[3]);
    int nthreads = atoi(argv[4]);
    uint64_t seed = strtoull(argv[5], NULL, 10);
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 16) nthreads = 16;

    init_tables();
    int rc = load_witness(in_path);
    if (rc != 0) {
        fprintf(stderr, "Failed to verify initial witness %s (rc=%d, M=%d)\n", in_path, rc, INIT_M);
        return 2;
    }
    GLOBAL_BEST_M = INIT_M;
    memcpy(GLOBAL_BEST_CODE, INIT_CODE, INIT_M * sizeof(int));
    printf("Loaded & verified initial witness: M=%d conflicts=0\n", INIT_M);
    printf("Running %d threads for %d seconds (seed=%llu)\n", nthreads, secs, (unsigned long long)seed);
    fflush(stdout);

    /* Strategy mix across 8 threads:
     * 0: plateau_chain, 1: tabu_1110, 2: tabu_1110(GLS), 3: lns_ruin_recreate,
     * 4: slice_release, 5: sa_dip_climb, 6: tabu_1110(GLS), 7: plateau_chain */
    int strat_map[16] = {0, 1, 1, 2, 3, 4, 1, 0, 2, 3, 1, 4, 0, 2, 3, 1};
    const char *strat_names[5] = {"plateau_chain", "tabu_1110", "lns_ruin_recreate", "slice_release", "sa_dip_climb"};

    pthread_t th[16];
    WorkerArg wa[16];
    for (int i = 0; i < nthreads; i++) {
        wa[i].tid = i;
        wa[i].strategy = strat_map[i];
        wa[i].seed = seed ^ (0x517cc1b727220a95ULL * (uint64_t)(i + 1));
        wa[i].state = (State *)malloc(sizeof(State));
        pthread_create(&th[i], NULL, worker_main, &wa[i]);
    }

    pthread_t tmr;
    pthread_create(&tmr, NULL, timer_thread, &secs);
    pthread_join(tmr, NULL);
    for (int i = 0; i < nthreads; i++) pthread_join(th[i], NULL);

    /* Save best witness always */
    FILE *fp = fopen(BEST_OUT_PATH, "w");
    if (fp) {
        for (int i = 0; i < GLOBAL_BEST_M; i++) {
            const int *c = COORDS[GLOBAL_BEST_CODE[i]];
            fprintf(fp, "%d %d %d %d %d %d\n", c[0], c[1], c[2], c[3], c[4], c[5]);
        }
        fclose(fp);
    }

    uint64_t tot_adds = 0, tot_rems = 0, tot_sw = 0, tot_23 = 0, tot_restarts = 0, tot_iter = 0;
    printf("\n--- Per-thread statistics ---\n");
    for (int i = 0; i < nthreads; i++) {
        State *s = wa[i].state;
        printf("T%d (%-17s): iter=%llu adds=%llu rems=%llu swaps11=%llu chk23=%llu restarts=%llu bestM=%d",
               i, strat_names[wa[i].strategy],
               (unsigned long long)s->iterations,
               (unsigned long long)s->adds,
               (unsigned long long)s->rems,
               (unsigned long long)s->swaps_1_1,
               (unsigned long long)s->checks_2_3,
               (unsigned long long)s->restarts,
               s->best_m);
        if (wa[i].strategy == 1) printf(" minConf1110=%d", s->min_conf_seen);
        if (wa[i].strategy == 3) printf(" bestSliceGain=%+d", s->best_slice_gain);
        printf("\n");
        tot_adds += s->adds;
        tot_rems += s->rems;
        tot_sw += s->swaps_1_1;
        tot_23 += s->checks_2_3;
        tot_restarts += s->restarts;
        tot_iter += s->iterations;
        free(s);
    }
    int vrc = verify_independent_set(GLOBAL_BEST_CODE, GLOBAL_BEST_M);
    printf("\nSUMMARY: best_M=%d init_M=%d verified_rc=%d tot_iter=%llu tot_adds=%llu tot_rems=%llu tot_swaps11=%llu tot_chk23=%llu tot_restarts=%llu\n",
           GLOBAL_BEST_M, INIT_M, vrc,
           (unsigned long long)tot_iter,
           (unsigned long long)tot_adds,
           (unsigned long long)tot_rems,
           (unsigned long long)tot_sw,
           (unsigned long long)tot_23,
           (unsigned long long)tot_restarts);
    return 0;
}
