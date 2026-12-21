/*
 * lns_d6_v2.c — Upgraded multi-strategy CPU LNS/tabu/Bohr-slab-release/swap-chain
 * solver for alpha(C_7^{\boxtimes 6}), seeded strictly from witness_wa_d6_func_1109.txt.
 *
 * New in v2:
 *   - Bohr-slab release along the 7 heavy Fourier modes discovered by 6D FFT
 *     (k0 = (-2,2,-2,2,0,2) with cosets [195,327,313,165,48,13,48], etc.)
 *   - Cavity-local tabu search targeting (removed + 1) inside each released slab/slice
 *   - Smart 1-step-lookahead tabu_1110 (prefers c1 swaps unlocking high-mobility owners)
 *   - Min-degree greedy recreate inside LNS (samples c0, picks min conflicts on remaining c0)
 *   - Tracks Hamming drift from initial M=1109, ax4 min/max slice, and exact c==1 hits
 *   - Periodically runs exact 1-out/2-in and 2-out/3-in scan on M=1109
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
#define N 117649
#define MAX_CODE 2048

static const int STRIDE[D] = {16807, 2401, 343, 49, 7, 1};
static int COORDS[N][D];
static int WSTEP[D][Q][3];

/* Top 7 heavy conjugate-pair Fourier/Bohr modes of witness_wa_d6_func_1109.txt */
#define N_BOHR 7
static const int BOHR_K[N_BOHR][D] = {
    {-2,  2, -2,  2,  0,  2},  /* |xhat/M|^2 = 0.278202, [195,327,313,165,48,13,48] */
    { 0,  0,  0,  0, -3,  0},  /* |xhat/M|^2 = 0.205823, [43,195,267,320,167,96,21] */
    {-1,  1,  1,  0,  0, -3},  /* |xhat/M|^2 = 0.190982, [294,171,60,53,61,167,303] */
    {-1, -1,  0, -3,  0,  1},  /* |xhat/M|^2 = 0.190852, [60,53,62,166,304,294,170] */
    { 3,  1, -1, -1,  0,  0},  /* |xhat/M|^2 = 0.190316, [53,62,165,303,294,172,60] */
    { 0,  3,  1, -1,  0,  1},  /* |xhat/M|^2 = 0.190316, [61,171,294,303,166,61,53] */
    {-1,  0, -3, -1,  0, -1},  /* |xhat/M|^2 = 0.189654, [304,164,62,53,61,172,293] */
};
static uint8_t BOHR_RES[N_BOHR][N];

static int INIT_M = 0;
static int INIT_CODE[MAX_CODE];
static uint8_t INIT_IN[N];

static pthread_mutex_t BEST_MTX = PTHREAD_MUTEX_INITIALIZER;
static int GLOBAL_BEST_M = 0;
static int GLOBAL_BEST_CODE[MAX_CODE];
static char BEST_OUT_PATH[1024];
static volatile int STOP_FLAG = 0;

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
        for (int b = 0; b < N_BOHR; b++) {
            int sum = 0;
            for (int a = 0; a < D; a++) sum += COORDS[v][a] * BOHR_K[b][a];
            sum %= Q;
            if (sum < 0) sum += Q;
            BOHR_RES[b][v] = (uint8_t)sum;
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

typedef struct {
    uint8_t in_code[N];
    uint8_t cnt[N];
    int code[MAX_CODE];
    int code_pos[N];
    int M;

    int c0[N];
    int c0_pos[N];
    int n_c0;

    int c1[N];
    int c1_pos[N];
    int n_c1;

    int total_conf;

    uint32_t tabu_rem[N];
    uint32_t tabu_add[N];
    uint32_t pen[N];
    uint8_t mask[N];

    /* Stats */
    uint64_t iterations;
    uint64_t adds;
    uint64_t rems;
    uint64_t swaps_1_1;
    uint64_t swaps_2_2;
    uint64_t checks_2_3;
    uint64_t restarts;
    uint64_t conf1_hits;
    int best_m;
    int min_conf_seen;
    int best_slab_gain;
    int max_hamming;
    int best_ax4_max_seen;
    int min_ax4_max_seen;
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
    s->n_c0 = N;
    s->n_c1 = 0;
    s->total_conf = 0;
    for (int v = 0; v < N; v++) { s->c0[v] = v; s->c0_pos[v] = v; }
}

static inline void state_add_v(State *s, int v) {
    s->in_code[v] = 1;
    s->code_pos[v] = s->M;
    s->code[s->M++] = v;
    s->total_conf += (int)s->cnt[v];
    s->adds++;

    const int *c = COORDS[v];
    const int *w0 = WSTEP[0][c[0]], *w1 = WSTEP[1][c[1]], *w2 = WSTEP[2][c[2]];
    const int *w3 = WSTEP[3][c[3]], *w4 = WSTEP[4][c[4]], *w5 = WSTEP[5][c[5]];
    for (int i0 = 0; i0 < 3; i0++) { int b0 = w0[i0];
    for (int i1 = 0; i1 < 3; i1++) { int b1 = b0 + w1[i1];
    for (int i2 = 0; i2 < 3; i2++) { int b2 = b1 + w2[i2];
    for (int i3 = 0; i3 < 3; i3++) { int b3 = b2 + w3[i3];
    for (int i4 = 0; i4 < 3; i4++) { int b4 = b3 + w4[i4];
    for (int i5 = 0; i5 < 3; i5++) {
        int p = b4 + w5[i5];
        uint8_t old = s->cnt[p];
        s->cnt[p] = old + 1;
        if (old == 0) { c0_del(s, p); c1_add(s, p); }
        else if (old == 1) { c1_del(s, p); }
    }}}}}}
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
    const int *w0 = WSTEP[0][c[0]], *w1 = WSTEP[1][c[1]], *w2 = WSTEP[2][c[2]];
    const int *w3 = WSTEP[3][c[3]], *w4 = WSTEP[4][c[4]], *w5 = WSTEP[5][c[5]];
    for (int i0 = 0; i0 < 3; i0++) { int b0 = w0[i0];
    for (int i1 = 0; i1 < 3; i1++) { int b1 = b0 + w1[i1];
    for (int i2 = 0; i2 < 3; i2++) { int b2 = b1 + w2[i2];
    for (int i3 = 0; i3 < 3; i3++) { int b3 = b2 + w3[i3];
    for (int i4 = 0; i4 < 3; i4++) { int b4 = b3 + w4[i4];
    for (int i5 = 0; i5 < 3; i5++) {
        int p = b4 + w5[i5];
        uint8_t old = s->cnt[p];
        s->cnt[p] = old - 1;
        if (old == 1) { c1_del(s, p); c0_add(s, p); }
        else if (old == 2) { c1_add(s, p); }
    }}}}}}
}

static void state_load_init(State *s) {
    state_clear(s);
    for (int i = 0; i < INIT_M; i++) state_add_v(s, INIT_CODE[i]);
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

static void update_geometry_stats(State *s) {
    if (s->M < INIT_M) return;
    int shared = 0;
    int a4[Q] = {0};
    for (int i = 0; i < s->M; i++) {
        int u = s->code[i];
        if (INIT_IN[u]) shared++;
        a4[COORDS[u][4]]++;
    }
    int ham = s->M - shared;
    if (ham > s->max_hamming) s->max_hamming = ham;
    int mx = 0;
    for (int r = 0; r < Q; r++) if (a4[r] > mx) mx = a4[r];
    if (mx > s->best_ax4_max_seen) s->best_ax4_max_seen = mx;
    if (mx < s->min_ax4_max_seen) s->min_ax4_max_seen = mx;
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
        }
    }
    pthread_mutex_unlock(&BEST_MTX);
}

static inline void greedy_pack_random(State *s, const char *strat) {
    while (s->n_c0 > 0) {
        int v = s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)];
        state_add_v(s, v);
    }
    if (s->total_conf == 0 && s->M > GLOBAL_BEST_M) report_best(s, strat);
}

/* Min-degree greedy recreate: sample up to K candidates from c0, pick the one
 * blocking the fewest other c0 vertices (fast when n_c0 is modest). */
static void greedy_pack_mindeg(State *s, const char *strat) {
    while (s->n_c0 > 0) {
        int pick;
        if (s->n_c0 <= 12) {
            pick = s->c0[0];
        } else {
            int sample = s->n_c0 < 24 ? s->n_c0 : 24;
            int best_deg = 1000000;
            pick = s->c0[0];
            for (int t = 0; t < sample; t++) {
                int cand = (s->n_c0 <= 24) ? s->c0[t] : s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)];
                int deg = 0;
                for (int j = 0; j < s->n_c0; j++) {
                    if (is_adj_or_eq(cand, s->c0[j])) deg++;
                    if (deg >= best_deg) break;
                }
                if (deg < best_deg || (deg == best_deg && rng_d(&s->rng) < 0.25)) {
                    best_deg = deg;
                    pick = cand;
                }
            }
        }
        state_add_v(s, pick);
    }
    if (s->total_conf == 0 && s->M > GLOBAL_BEST_M) report_best(s, strat);
}

static inline int find_unique_owner(const State *s, int v) {
    const int *c = COORDS[v];
    const int *w0 = WSTEP[0][c[0]], *w1 = WSTEP[1][c[1]], *w2 = WSTEP[2][c[2]];
    const int *w3 = WSTEP[3][c[3]], *w4 = WSTEP[4][c[4]], *w5 = WSTEP[5][c[5]];
    for (int i0 = 0; i0 < 3; i0++) { int b0 = w0[i0];
    for (int i1 = 0; i1 < 3; i1++) { int b1 = b0 + w1[i1];
    for (int i2 = 0; i2 < 3; i2++) { int b2 = b1 + w2[i2];
    for (int i3 = 0; i3 < 3; i3++) { int b3 = b2 + w3[i3];
    for (int i4 = 0; i4 < 3; i4++) { int b4 = b3 + w4[i4];
    for (int i5 = 0; i5 < 3; i5++) {
        int p = b4 + w5[i5];
        if (s->in_code[p]) return p;
    }}}}}}
    return -1;
}

static inline int find_two_owners(const State *s, int v, int *o1, int *o2) {
    int found = 0;
    const int *c = COORDS[v];
    const int *w0 = WSTEP[0][c[0]], *w1 = WSTEP[1][c[1]], *w2 = WSTEP[2][c[2]];
    const int *w3 = WSTEP[3][c[3]], *w4 = WSTEP[4][c[4]], *w5 = WSTEP[5][c[5]];
    for (int i0 = 0; i0 < 3; i0++) { int b0 = w0[i0];
    for (int i1 = 0; i1 < 3; i1++) { int b1 = b0 + w1[i1];
    for (int i2 = 0; i2 < 3; i2++) { int b2 = b1 + w2[i2];
    for (int i3 = 0; i3 < 3; i3++) { int b3 = b2 + w3[i3];
    for (int i4 = 0; i4 < 3; i4++) { int b4 = b3 + w4[i4];
    for (int i5 = 0; i5 < 3; i5++) {
        int p = b4 + w5[i5];
        if (s->in_code[p]) {
            if (found == 0) *o1 = p;
            else { *o2 = p; return 2; }
            found++;
        }
    }}}}}}
    return found;
}

/* Exact 1-out/2-in and exact 2-out/3-in scan (fast!) */
static int exact_1_2_and_2_3(State *s, const char *strat) {
    s->checks_2_3++;
    int c1_non[2048], ow1[2048], n1 = 0;
    for (int i = 0; i < s->n_c1 && n1 < 2048; i++) {
        int v = s->c1[i];
        if (!s->in_code[v]) { c1_non[n1] = v; ow1[n1] = find_unique_owner(s, v); n1++; }
    }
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
    /* Scan all c2 vertices */
    for (int v = 0; v < N; v++) {
        if (s->cnt[v] == 2 && !s->in_code[v]) {
            int u, w;
            if (find_two_owners(s, v, &u, &w) == 2) {
                state_rem_v(s, u);
                state_rem_v(s, w);
                if (s->n_c0 >= 3) {
                    int pool[64], np = s->n_c0 < 64 ? s->n_c0 : 64;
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

static inline int do_1_swap(State *s, int check_tabu, uint32_t iter, int tenure, int use_mask) {
    if (s->n_c1 <= s->M) return 0;
    int tries = use_mask ? 96 : 48;
    for (int t = 0; t < tries; t++) {
        int v = s->c1[rng_int(&s->rng, (uint32_t)s->n_c1)];
        if (s->in_code[v]) continue;
        if (use_mask && !s->mask[v]) continue;
        if (check_tabu && s->tabu_add[v] > iter) continue;
        int u = find_unique_owner(s, v);
        if (u < 0) continue;
        if (use_mask && !s->mask[u]) continue;
        if (check_tabu && s->tabu_rem[u] > iter) continue;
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

/* Strategy 0: Plateau 1-swap + 2-out/2-in barrier hopping + exact 1-2/2-3 scan */
static void run_plateau_2swap(State *s, int tid) {
    state_load_init(s);
    memset(s->tabu_add, 0, sizeof(s->tabu_add));
    memset(s->tabu_rem, 0, sizeof(s->tabu_rem));
    uint32_t iter = 0;
    int continuous = (tid % 2 == 1);

    while (!STOP_FLAG) {
        iter++;
        s->iterations++;
        if (s->n_c0 > 0) greedy_pack_random(s, "plateau_2swap");

        /* Mix 1-out/1-in (96%) and 2-out/2-in kicks (4%) */
        if (rng_int(&s->rng, 25) == 0) {
            /* Pick random c2 vertex, remove both owners, insert v, greedy pack */
            int did = 0;
            for (int t = 0; t < 100; t++) {
                int v = rng_int(&s->rng, N);
                if (s->cnt[v] == 2 && !s->in_code[v]) {
                    int u, w;
                    if (find_two_owners(s, v, &u, &w) == 2) {
                        state_rem_v(s, u);
                        state_rem_v(s, w);
                        state_add_v(s, v);
                        greedy_pack_random(s, "plateau_2swap");
                        if (s->M >= INIT_M) { s->swaps_2_2++; did = 1; break; }
                        /* Revert quickly if it dropped below INIT_M */
                        if (s->M < INIT_M) {
                            /* undo any newly added? Just let next loop re-climb if close */
                            did = 1;
                            break;
                        }
                    }
                }
            }
            (void)did;
        } else {
            int tenure = 10 + (int)rng_int(&s->rng, 30);
            if (!do_1_swap(s, 1, iter, tenure, 0)) do_1_swap(s, 0, iter, 0, 0);
        }
        if (s->n_c0 > 0) greedy_pack_random(s, "plateau_2swap");
        if (s->M > GLOBAL_BEST_M && s->total_conf == 0) report_best(s, "plateau_2swap");

        /* Re-climb if a 2-out kick dipped to 1108 */
        if (s->M < INIT_M) {
            for (int r = 0; r < 60 && s->M < INIT_M; r++) {
                do_1_swap(s, 0, iter, 0, 0);
                greedy_pack_random(s, "plateau_2swap");
            }
            if (s->M < INIT_M) { state_load_init(s); s->restarts++; }
        }
        if (iter % 2000 == 0 && s->M >= INIT_M && s->total_conf == 0) {
            update_geometry_stats(s);
            exact_1_2_and_2_3(s, "plateau_2swap");
        }
        if (!continuous && iter % 25000 == 0) {
            state_load_init(s);
            s->restarts++;
        }
    }
}

/* Strategy 1: Smart lookahead tabu_1110 with GLS weights + exact 1-2/2-3 on conf==1 */
static void run_tabu_1110_smart(State *s, int tid) {
    int target_M = INIT_M + 1;
    uint32_t iter = 0;
    int use_gls = (tid % 2 == 1);
    int restart_len = 40000 + (tid % 3) * 20000;

    while (!STOP_FLAG) {
        state_load_init(s);
        memset(s->tabu_add, 0, sizeof(s->tabu_add));
        memset(s->tabu_rem, 0, sizeof(s->tabu_rem));
        memset(s->pen, 0, sizeof(s->pen));
        s->restarts++;

        /* Random plateau drift to diversify entry basin */
        int drift = (int)rng_int(&s->rng, 1000);
        for (int k = 0; k < drift; k++) {
            do_1_swap(s, 0, 0, 0, 0);
            if (s->n_c0 > 0) greedy_pack_random(s, "tabu_1110_smart");
        }
        /* Insert minimum-conflict vertex to hit target_M */
        while (s->M < target_M) {
            if (s->n_c0 > 0) state_add_v(s, s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)]);
            else {
                int picked = -1;
                for (int t = 0; t < 200 && s->n_c1 > s->M; t++) {
                    int cand = s->c1[rng_int(&s->rng, (uint32_t)s->n_c1)];
                    if (!s->in_code[cand]) { picked = cand; break; }
                }
                if (picked < 0) picked = rng_int(&s->rng, N);
                if (!s->in_code[picked]) state_add_v(s, picked);
            }
        }
        if (s->total_conf == 0) { report_best(s, "tabu_1110_smart"); target_M = s->M + 1; continue; }

        int stagnant = 0, local_best = s->total_conf;
        for (int step = 0; step < restart_len && !STOP_FLAG; step++) {
            iter++;
            s->iterations++;
            if (s->total_conf == 1) s->conf1_hits++;
            if (s->total_conf < s->min_conf_seen) s->min_conf_seen = s->total_conf;
            if (s->total_conf < local_best) { local_best = s->total_conf; stagnant = 0; }
            else stagnant++;

            int conf_u[128], nc = 0, max_cu = 0;
            for (int i = 0; i < s->M; i++) {
                int u = s->code[i], cu = (int)s->cnt[u] - 1;
                if (cu > 0) {
                    if (nc < 128) conf_u[nc++] = u;
                    if (cu > max_cu) max_cu = cu;
                }
            }
            if (nc == 0) { report_best(s, "tabu_1110_smart"); target_M = s->M + 1; break; }

            /* Pick highest-conflict (or weighted non-tabu) u */
            int u = -1, best_u_sc = -1000000;
            for (int t = 0; t < nc; t++) {
                int cand = conf_u[t];
                if (s->tabu_rem[cand] > iter && nc > 2) continue;
                int cu = (int)s->cnt[cand] - 1;
                int sc = cu * 100 - (use_gls ? (int)s->pen[cand] : 0) + (int)rng_int(&s->rng, 50);
                if (sc > best_u_sc) { best_u_sc = sc; u = cand; }
            }
            if (u < 0) u = conf_u[rng_int(&s->rng, (uint32_t)nc)];

            int old_conf = s->total_conf;
            state_rem_v(s, u);

            /* If removing u yielded 0 conflicts AND free vertices exist, instant WIN! */
            if (s->total_conf == 0 && s->n_c0 > 0) {
                state_add_v(s, s->c0[0]);
                report_best(s, "tabu_1110_smart");
                target_M = s->M + 1;
                break;
            }
            /* Pick best v with 1-step lookahead on c1's unique owner */
            int best_v = -1, best_val = 1000000000, ties = 0;
            if (s->n_c0 > 0) {
                int samp = s->n_c0 < 64 ? s->n_c0 : 64;
                for (int t = 0; t < samp; t++) {
                    int v = (s->n_c0 <= 64) ? s->c0[t] : s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)];
                    if (v == u) continue;
                    if (s->tabu_add[v] > iter && s->total_conf >= old_conf) continue;
                    int val = use_gls ? (int)s->pen[v] * 4 : 0;
                    if (val < best_val) { best_val = val; best_v = v; ties = 1; }
                    else if (val == best_val && rng_int(&s->rng, (uint32_t)(++ties)) == 0) best_v = v;
                }
            }
            if (best_v < 0) {
                int samp = 96;
                for (int t = 0; t < samp && s->n_c1 > s->M; t++) {
                    int v = s->c1[rng_int(&s->rng, (uint32_t)s->n_c1)];
                    if (s->in_code[v] || v == u) continue;
                    if (s->tabu_add[v] > iter && s->total_conf + 1 >= old_conf) continue;
                    int val = 1000 + (use_gls ? (int)s->pen[v] * 4 : 0);
                    /* Lookahead bonus if v's neighbor w is NOT tabu */
                    int w = find_unique_owner(s, v);
                    if (w >= 0 && s->tabu_rem[w] > iter) val += 40;
                    if (w >= 0 && use_gls) val += (int)s->pen[w];
                    if (val < best_val) { best_val = val; best_v = v; ties = 1; }
                    else if (val == best_val && rng_int(&s->rng, (uint32_t)(++ties)) == 0) best_v = v;
                }
            }
            if (best_v < 0) {
                for (int t = 0; t < 160; t++) {
                    int v = rng_int(&s->rng, N);
                    if (s->in_code[v] || v == u) continue;
                    int val = (int)s->cnt[v] * 1000 + (use_gls ? (int)s->pen[v] * 4 : 0);
                    if (val < best_val) { best_val = val; best_v = v; ties = 1; }
                    else if (val == best_val && rng_int(&s->rng, (uint32_t)(++ties)) == 0) best_v = v;
                }
            }
            if (best_v < 0) best_v = u;
            state_add_v(s, best_v);
            s->swaps_1_1++;

            int ten = 8 + (int)rng_int(&s->rng, 24);
            s->tabu_add[u] = iter + (uint32_t)ten;
            s->tabu_rem[best_v] = iter + (uint32_t)(ten / 2 + 2);

            if (s->total_conf == 0) { report_best(s, "tabu_1110_smart"); target_M = s->M + 1; break; }
            if (use_gls && stagnant > 0 && stagnant % 30 == 0) {
                for (int i = 0; i < nc; i++) s->pen[conf_u[i]]++;
            }
            if (stagnant >= 3500) {
                stagnant = 0;
                int kick = 3 + (int)rng_int(&s->rng, 8);
                for (int k = 0; k < kick; k++) state_rem_v(s, s->code[rng_int(&s->rng, (uint32_t)s->M)]);
                while (s->M < target_M) {
                    if (s->n_c0 > 0) state_add_v(s, s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)]);
                    else if (s->n_c1 > s->M) {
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

/* Strategy 2: Bohr-Slab + Axis-Slice Release with DEEP cavity-local tabu + conflict-free polish */
static void run_bohr_slab_release(State *s, int tid) {
    State *saved = (State *)malloc(sizeof(State));
    while (!STOP_FLAG) {
        s->iterations++;
        s->restarts++;
        state_load_init(s);

        /* Choose either heavy Bohr mode release (70%) or axis-aligned slice release (30%) */
        int use_bohr = (rng_int(&s->rng, 10) < 7);
        int allow[Q] = {0};
        int s0 = (int)rng_int(&s->rng, Q);
        int width = 1 + (int)rng_int(&s->rng, 3); /* 1, 2, or 3 consecutive cosets */
        for (int w = 0; w < width; w++) allow[(s0 + w) % Q] = 1;
        if (rng_int(&s->rng, 4) == 0) {
            /* gap-2 pair */
            memset(allow, 0, sizeof(allow));
            allow[s0] = 1;
            allow[(s0 + 2) % Q] = 1;
        }

        if (use_bohr) {
            int b = (tid % 2 == 0) ? (int)rng_int(&s->rng, N_BOHR) : 0; /* emphasize k0 too */
            for (int v = 0; v < N; v++) s->mask[v] = (uint8_t)allow[BOHR_RES[b][v]];
        } else {
            int ax = (rng_int(&s->rng, 2) == 0) ? 4 : (int)rng_int(&s->rng, D);
            for (int v = 0; v < N; v++) s->mask[v] = (uint8_t)allow[COORDS[v][ax]];
        }

        int base_M = s->M;
        int removed = 0;
        for (int i = s->M - 1; i >= 0; i--) {
            int u = s->code[i];
            if (s->mask[u]) { state_rem_v(s, u); removed++; }
        }
        if (removed == 0) continue;
        state_copy(saved, s);

        /* Build cavity candidate array for fast tabu sampling */
        int *cav = (int *)malloc(N * sizeof(int));
        int n_cav = 0;
        for (int v = 0; v < N; v++) {
            if (s->mask[v] && s->cnt[v] == 0) cav[n_cav++] = v;
        }
        if (n_cav <= removed) { free(cav); continue; }

        /* Run 8 deep restarts of cavity-local tabu targeting base_M + 1 */
        int target_M = base_M + 1;
        for (int rep = 0; rep < 8 && !STOP_FLAG; rep++) {
            state_copy(s, saved);
            /* Pack cavity with random conflict-free greedy */
            int shuffled_tries = 0;
            while (s->n_c0 > 0 && shuffled_tries < 40) {
                int pick = -1;
                for (int t = 0; t < 16; t++) {
                    int cand = s->c0[rng_int(&s->rng, (uint32_t)s->n_c0)];
                    if (s->mask[cand]) { pick = cand; break; }
                }
                if (pick < 0) {
                    for (int i = 0; i < s->n_c0; i++) if (s->mask[s->c0[i]]) { pick = s->c0[i]; break; }
                }
                if (pick < 0) break;
                state_add_v(s, pick);
                shuffled_tries = 0;
            }
            /* Also add any unmasked free vertices */
            if (s->n_c0 > 0) greedy_pack_random(s, "bohr_slab_release");
            int gain0 = s->M - base_M;
            if (gain0 > s->best_slab_gain) s->best_slab_gain = gain0;
            if (s->M > GLOBAL_BEST_M) report_best(s, "bohr_slab_release");

            /* Force cavity to target_M and run fast 1-out/1-in cavity tabu */
            while (s->M < target_M) {
                int rv = cav[rng_int(&s->rng, (uint32_t)n_cav)];
                if (!s->in_code[rv]) state_add_v(s, rv);
            }
            memset(s->tabu_add, 0, sizeof(s->tabu_add));
            memset(s->tabu_rem, 0, sizeof(s->tabu_rem));
            int steps = (removed < 200) ? 1500 : 4000;
            for (int st = 1; st <= steps && !STOP_FLAG; st++) {
                if (s->total_conf == 0) {
                    report_best(s, "bohr_slab_release");
                    s->best_slab_gain = s->M - base_M;
                    target_M = s->M + 1;
                    break;
                }
                int conf_u[128], nc = 0;
                for (int i = 0; i < s->M; i++) {
                    int u = s->code[i];
                    if (s->mask[u] && s->cnt[u] > 1 && nc < 128) conf_u[nc++] = u;
                }
                if (nc == 0) break;
                int u = conf_u[rng_int(&s->rng, (uint32_t)nc)];
                state_rem_v(s, u);
                int best_v = -1, best_c = 999;
                for (int t = 0; t < 64; t++) {
                    int cand = cav[rng_int(&s->rng, (uint32_t)n_cav)];
                    if (s->in_code[cand] || cand == u) continue;
                    if (s->tabu_add[cand] > (uint32_t)st && s->cnt[cand] > 0) continue;
                    int c = (int)s->cnt[cand];
                    if (c < best_c) { best_c = c; best_v = cand; if (c == 0) break; }
                }
                if (best_v < 0) best_v = u;
                state_add_v(s, best_v);
                s->swaps_1_1++;
                s->tabu_add[u] = (uint32_t)(st + 10);
                if (s->total_conf == 0) {
                    report_best(s, "bohr_slab_release");
                    s->best_slab_gain = s->M - base_M;
                    target_M = s->M + 1;
                    break;
                }
            }
        }
        free(cav);
    }
    free(saved);
}

/* Strategy 3: Heavy min-degree LNS ruin-and-recreate */
static void run_lns_mindeg(State *s, int tid) {
    State *best_local = (State *)malloc(sizeof(State));
    state_load_init(s);
    state_copy(best_local, s);
    int stagnant = 0;
    (void)tid;

    while (!STOP_FLAG) {
        s->iterations++;
        s->restarts++;
        state_copy(s, best_local);

        int op = (int)rng_int(&s->rng, 3);
        int nr = 0;
        if (op == 0) {
            int k = 6 + (int)rng_int(&s->rng, 45);
            for (int i = 0; i < k && s->M > 0; i++) {
                state_rem_v(s, s->code[rng_int(&s->rng, (uint32_t)s->M)]);
                nr++;
            }
        } else if (op == 1) {
            /* Bohr ball destroy: pick a random codeword & remove nearby inside a random Bohr mode */
            int center = s->code[rng_int(&s->rng, (uint32_t)s->M)];
            int b = (int)rng_int(&s->rng, N_BOHR);
            int cb = BOHR_RES[b][center];
            for (int i = s->M - 1; i >= 0 && nr < 60; i--) {
                int u = s->code[i];
                int db = abs((int)BOHR_RES[b][u] - cb);
                if (db > 3) db = Q - db;
                if (db <= 1 && rng_int(&s->rng, 6) == 0) { state_rem_v(s, u); nr++; }
            }
        } else {
            /* c2 hotspot + radius-2 ball */
            int center = s->code[rng_int(&s->rng, (uint32_t)s->M)];
            for (int i = s->M - 1; i >= 0 && nr < 70; i--) {
                int u = s->code[i];
                int md = 0;
                for (int a = 0; a < D; a++) {
                    int df = abs(COORDS[u][a] - COORDS[center][a]);
                    if (df > 3) df = Q - df;
                    if (df > md) md = df;
                }
                if (md <= 2) { state_rem_v(s, u); nr++; }
            }
        }
        greedy_pack_mindeg(s, "lns_mindeg");
        for (int p = 0; p < 150; p++) {
            if (s->n_c0 > 0) greedy_pack_random(s, "lns_mindeg");
            if (!do_1_swap(s, 0, 0, 0, 0)) break;
        }
        if (s->n_c0 > 0) greedy_pack_random(s, "lns_mindeg");

        if (s->M > best_local->M && s->total_conf == 0) {
            state_copy(best_local, s);
            report_best(s, "lns_mindeg");
            stagnant = 0;
        } else if (s->M == best_local->M && s->total_conf == 0) {
            update_geometry_stats(s);
            if (rng_d(&s->rng) < 0.45) state_copy(best_local, s);
            stagnant++;
        } else {
            stagnant++;
        }
        if (stagnant > 350) { state_load_init(best_local); stagnant = 0; }
    }
    free(best_local);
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
    s->best_slab_gain = -999;
    s->min_ax4_max_seen = 9999;
    s->best_ax4_max_seen = 0;
    switch (wa->strategy) {
        case 0: run_plateau_2swap(s, wa->tid); break;
        case 1: run_tabu_1110_smart(s, wa->tid); break;
        case 2: run_bohr_slab_release(s, wa->tid); break;
        case 3: run_lns_mindeg(s, wa->tid); break;
        default: run_tabu_1110_smart(s, wa->tid); break;
    }
    return NULL;
}

static int load_witness(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) { perror("fopen"); return -1; }
    INIT_M = 0;
    memset(INIT_IN, 0, sizeof(INIT_IN));
    int c[D];
    while (fscanf(fp, "%d %d %d %d %d %d", &c[0], &c[1], &c[2], &c[3], &c[4], &c[5]) == 6) {
        int v = pack_coords(c);
        INIT_CODE[INIT_M++] = v;
        INIT_IN[v] = 1;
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
    printf("Running v2 (%d threads, %d s, seed=%llu)\n", nthreads, secs, (unsigned long long)seed);
    fflush(stdout);

    int strat_map[16] = {0, 1, 1, 2, 2, 3, 1, 0, 2, 1, 3, 0, 2, 1, 3, 0};
    const char *strat_names[4] = {"plateau_2swap", "tabu_1110_smart", "bohr_slab_rel", "lns_mindeg"};

    pthread_t th[16];
    WorkerArg wa[16];
    for (int i = 0; i < nthreads; i++) {
        wa[i].tid = i;
        wa[i].strategy = strat_map[i];
        wa[i].seed = seed ^ (0x9e3779b97f4a7c15ULL * (uint64_t)(i + 1));
        wa[i].state = (State *)malloc(sizeof(State));
        pthread_create(&th[i], NULL, worker_main, &wa[i]);
    }
    pthread_t tmr;
    pthread_create(&tmr, NULL, timer_thread, &secs);
    pthread_join(tmr, NULL);
    for (int i = 0; i < nthreads; i++) pthread_join(th[i], NULL);

    FILE *fp = fopen(BEST_OUT_PATH, "w");
    if (fp) {
        for (int i = 0; i < GLOBAL_BEST_M; i++) {
            const int *c = COORDS[GLOBAL_BEST_CODE[i]];
            fprintf(fp, "%d %d %d %d %d %d\n", c[0], c[1], c[2], c[3], c[4], c[5]);
        }
        fclose(fp);
    }

    uint64_t tot_adds = 0, tot_rems = 0, tot_sw = 0, tot_sw2 = 0, tot_23 = 0, tot_restarts = 0, tot_iter = 0, tot_c1 = 0;
    int max_ham = 0;
    printf("\n--- Per-thread v2 statistics ---\n");
    for (int i = 0; i < nthreads; i++) {
        State *s = wa[i].state;
        printf("T%d (%-15s): iter=%llu adds=%llu sw11=%llu sw22=%llu chk23=%llu rst=%llu bestM=%d",
               i, strat_names[wa[i].strategy],
               (unsigned long long)s->iterations,
               (unsigned long long)s->adds,
               (unsigned long long)s->swaps_1_1,
               (unsigned long long)s->swaps_2_2,
               (unsigned long long)s->checks_2_3,
               (unsigned long long)s->restarts,
               s->best_m);
        if (wa[i].strategy == 1) printf(" minC=%d c1hits=%llu", s->min_conf_seen, (unsigned long long)s->conf1_hits);
        if (wa[i].strategy == 2) printf(" bestSlabGain=%+d", s->best_slab_gain);
        if (s->max_hamming > 0) printf(" maxHam=%d ax4max=[%d,%d]", s->max_hamming, s->min_ax4_max_seen, s->best_ax4_max_seen);
        printf("\n");
        tot_adds += s->adds; tot_rems += s->rems; tot_sw += s->swaps_1_1;
        tot_sw2 += s->swaps_2_2; tot_23 += s->checks_2_3; tot_restarts += s->restarts;
        tot_iter += s->iterations; tot_c1 += s->conf1_hits;
        if (s->max_hamming > max_ham) max_ham = s->max_hamming;
        free(s);
    }
    int vrc = verify_independent_set(GLOBAL_BEST_CODE, GLOBAL_BEST_M);
    printf("\nSUMMARY_V2: best_M=%d init_M=%d verified_rc=%d max_ham=%d tot_iter=%llu tot_adds=%llu tot_rems=%llu tot_swaps11=%llu tot_swaps22=%llu tot_chk23=%llu tot_conf1_hits=%llu tot_restarts=%llu\n",
           GLOBAL_BEST_M, INIT_M, vrc, max_ham,
           (unsigned long long)tot_iter,
           (unsigned long long)tot_adds,
           (unsigned long long)tot_rems,
           (unsigned long long)tot_sw,
           (unsigned long long)tot_sw2,
           (unsigned long long)tot_23,
           (unsigned long long)tot_c1,
           (unsigned long long)tot_restarts);
    return 0;
}
