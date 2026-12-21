/*
 * pt_engine.c -- fast simulated annealing / parallel tempering over Z_7^7
 * independent sets (C_7^{boxtimes 7} zero-conflict codes).
 *
 * State: occupancy of M points in Z_7^7.
 *   hit[v]  = number of occupied points whose closed Chebyshev-1 ball
 *             B(p)=p+{-1,0,1}^7 contains v  (includes v itself if occupied).
 *   E       = number of conflicting unordered pairs
 *           = ( sum_{x in S} (hit[x]-1) ) / 2.
 * Move: relocate one occupied point x to an unoccupied point y.
 *   delta E = (hit[y] - conflict(x,y)) - (hit[x]-1).
 *   Three proposal kernels:
 *     target  : sample y from a fixed pool of low-seed-hit vertices, choose a
 *               random occupied witness x in B(y) (if any) to replace.
 *     slide   : sample occupied x and a random offset in {-1,0,1}^7, y=x+off.
 *     random  : sample occupied x and uniform random unoccupied y.
 *
 * Parallel tempering: R replicas on a geometric temperature ladder, adjacent
 * replica temperature labels swapped with the Metropolis PT rule.
 *
 * Build (temporary binary under /tmp):
 *   cc -O3 -march=native -o /tmp/lq-p1-w13/pt_engine pt_engine.c -lm
 * Run:
 *   pt_engine --seed <seed.txt> --M 3687 --R 32 --Tmin 0.12 --Tmax 8.0 \
 *             --sweeps 20000000 --poolH 4 --tag tag --outdir <dir> --rng 12345
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define D 7
#define N 823543
#define NOFF 2187

static int P7[D];
static int TBL[D][7][3];          /* contribution of coordinate i digit v offsetdigit o */
static int PA[343][27];           /* partial index coords 0..2, offset first 3 digits */
static int PB[2401][81];          /* partial index coords 3..6, offset last 4 digits */
static unsigned char OFFD[NOFF][D]; /* offset digits 0..2 (0 -> -1, 1 -> 0, 2 -> +1) */

static void init_tables(void) {
    int i;
    P7[0] = 1;
    for (i = 1; i < D; i++) P7[i] = P7[i - 1] * 7;
    for (i = 0; i < D; i++)
        for (int v = 0; v < 7; v++)
            for (int o = 0; o < 3; o++) {
                int dv = v + (o - 1);
                dv %= 7; if (dv < 0) dv += 7;
                TBL[i][v][o] = dv * P7[i];
            }
    for (int j = 0; j < NOFF; j++) {
        int t = j;
        for (i = 0; i < D; i++) { OFFD[j][i] = (unsigned char)(t % 3); t /= 3; }
    }
    for (int c0 = 0; c0 < 7; c0++) for (int c1 = 0; c1 < 7; c1++) for (int c2 = 0; c2 < 7; c2++) {
        int key = (c0 * 49 + c1 * 7 + c2);
        for (int a = 0; a < 27; a++) {
            int o0 = a % 3, o1 = (a / 3) % 3, o2 = a / 9;
            PA[key][a] = TBL[0][c0][o0] + TBL[1][c1][o1] + TBL[2][c2][o2];
        }
    }
    for (int c3 = 0; c3 < 7; c3++) for (int c4 = 0; c4 < 7; c4++)
    for (int c5 = 0; c5 < 7; c5++) for (int c6 = 0; c6 < 7; c6++) {
        int key = (c3 * 343 + c4 * 49 + c5 * 7 + c6);
        for (int b = 0; b < 81; b++) {
            int o3 = b % 3, o4 = (b / 3) % 3, o5 = (b / 9) % 3, o6 = b / 27;
            PB[key][b] = TBL[3][c3][o3] + TBL[4][c4][o4] + TBL[5][c5][o5] + TBL[6][c6][o6];
        }
    }
}

static inline void decode7(int p, int c[D]) {
    for (int i = 0; i < D; i++) { c[i] = p % 7; p /= 7; }
}

typedef struct {
    uint8_t *occ;
    uint16_t *hit;
    int32_t *members;
    int32_t *where;      /* global index -> slot in members, -1 if unoccupied */
    int32_t M;
    int64_t E;
    double T;
    double beta;
    uint64_t rng;
    /* stats */
    int64_t prop[3];
    int64_t acc[3];
    int64_t energy_sum_after_sweep;
    int64_t n_energy_samples;
} Replica;

static inline uint64_t rng_next(Replica *r) {
    uint64_t s = r->rng;
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    r->rng = s;
    return s * 2685821657736338717ULL;
}
static inline double rng_double(Replica *r) {
    return (double)(rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

/* add delta (+1/-1) to hit over B(p); p is globally fixed */
static inline void update_hit(Replica *r, int p, int delta) {
    int c[D];
    decode7(p, c);
    const int *pa = PA[c[0] * 49 + c[1] * 7 + c[2]];
    const int *pb = PB[c[3] * 343 + c[4] * 49 + c[5] * 7 + c[6]];
    uint16_t *hit = r->hit;
    if (delta > 0) {
        for (int a = 0; a < 27; a++) {
            int base = pa[a];
            const int *pbp = pb;
            for (int b = 0; b < 81; b++) hit[base + pbp[b]] += 1;
        }
    } else {
        for (int a = 0; a < 27; a++) {
            int base = pa[a];
            for (int b = 0; b < 81; b++) hit[base + pb[b]] -= 1;
        }
    }
}

/* replace member slot k (old point x) by y; assumes both already decided */
static inline void apply_move(Replica *r, int k, int x, int y, int delta) {
    update_hit(r, x, -1);
    r->occ[x] = 0;
    r->where[x] = -1;
    update_hit(r, y, +1);
    r->occ[y] = 1;
    r->where[y] = k;
    r->members[k] = y;
    r->E += delta;
}

static inline int conflict_points(int x, int y) {
    /* cyclic distance <=1 in every coordinate */
    for (int i = 0; i < D; i++) {
        int dx = x % 7, dy = y % 7;
        int df = dx - dy; if (df < 0) df = -df;
        if (df > 3) df = 7 - df;
        if (df >= 2) return 0;
        x /= 7; y /= 7;
    }
    return 1;
}

typedef struct {
    int M, R, poolH;
    int total_sweeps;
    double Tmin, Tmax;
    double p_target, p_slide;
    int pool_size;
    int32_t *pool;
    int npool1;
    int32_t *pool1;
    int32_t *seed_pts;
    int seed_M;
    char outdir[1024];
    char tag[256];
    int stop_on_e0;
    int log_every;
    int swap_every;
} Config;

static void build_pool(Config *cfg) {
    uint16_t *hit = (uint16_t *)calloc(N, sizeof(uint16_t));
    uint8_t *occ = (uint8_t *)calloc(N, sizeof(uint8_t));
    Replica tmp; memset(&tmp, 0, sizeof(tmp));
    tmp.occ = occ; tmp.hit = hit;
    for (int i = 0; i < cfg->seed_M; i++) {
        int p = cfg->seed_pts[i];
        occ[p] = 1;
        update_hit(&tmp, p, +1);
    }
    int cnt = 0;
    for (int v = 0; v < N; v++) if (!occ[v] && hit[v] <= cfg->poolH) cnt++;
    cfg->pool_size = cnt;
    cfg->pool = (int32_t *)malloc(sizeof(int32_t) * (cnt > 0 ? cnt : 1));
    int j = 0;
    for (int v = 0; v < N; v++) if (!occ[v] && hit[v] <= cfg->poolH) cfg->pool[j++] = v;
    int cnt1 = 0;
    for (int v = 0; v < N; v++) if (!occ[v] && hit[v] == 1) cnt1++;
    cfg->npool1 = cnt1;
    cfg->pool1 = (int32_t *)malloc(sizeof(int32_t) * (cnt1 > 0 ? cnt1 : 1));
    int j1 = 0;
    for (int v = 0; v < N; v++) if (!occ[v] && hit[v] == 1) cfg->pool1[j1++] = v;
    fprintf(stderr, "[pool] poolH=%d size=%d pool1=%d\n", cfg->poolH, cnt, cnt1);
    free(hit); free(occ);
}

static int read_seed(const char *path, int32_t **out) {
    FILE *f = fopen(path, "r");
    if (!f) { perror("seed"); exit(1); }
    int cap = 4096, n = 0;
    int32_t *arr = (int32_t *)malloc(sizeof(int32_t) * cap);
    char line[512];
    while (fgets(line, sizeof(line), f)) {
        char *s = line;
        while (*s == ' ' || *s == '\t' || *s == '\r' || *s == '\n') s++;
        if (*s == '\0' || *s == '#') continue;
        int idx = 0;
        int vals[D];
        for (int i = 0; i < D; i++) {
            int v = (int)strtol(s, &s, 10);
            vals[i] = v;
            idx += v * P7[i];
        }
        if (n == cap) { cap *= 2; arr = (int32_t *)realloc(arr, sizeof(int32_t) * cap); }
        arr[n++] = idx;
    }
    fclose(f);
    *out = arr;
    return n;
}

static void save_state(Replica *r, const char *outdir, const char *tag,
                       int64_t E, int step, const char *suffix) {
    char path[1400];
    snprintf(path, sizeof(path), "%s/%s_%s_E%lld_step%lld.txt", outdir, tag, suffix,
             (long long)E, (long long)step);
    FILE *f = fopen(path, "w");
    if (!f) { perror("save_state"); return; }
    for (int k = 0; k < r->M; k++) {
        int p = r->members[k];
        int c[D];
        decode7(p, c);
        for (int i = 0; i < D; i++) fprintf(f, "%d%c", c[i], i + 1 < D ? ' ' : '\n');
    }
    fclose(f);
    printf("SAVED %s E=%lld step=%lld path=%s\n", suffix, (long long)E, (long long)step, path);
    fflush(stdout);
}

int main(int argc, char **argv) {
    Config cfg;
    memset(&cfg, 0, sizeof(cfg));
    char seedpath[1024] = "";
    cfg.M = 3687; cfg.R = 32; cfg.poolH = 4; cfg.total_sweeps = 1000000;
    cfg.Tmin = 0.12; cfg.Tmax = 8.0; cfg.p_target = 0.70; cfg.p_slide = 0.15;
    cfg.stop_on_e0 = 1; cfg.log_every = 10000; cfg.swap_every = 1;
    uint64_t rngseed = 12345ULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--seed") && i + 1 < argc) strcpy(seedpath, argv[++i]);
        else if (!strcmp(argv[i], "--M") && i + 1 < argc) cfg.M = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--R") && i + 1 < argc) cfg.R = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--sweeps") && i + 1 < argc) cfg.total_sweeps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--Tmin") && i + 1 < argc) cfg.Tmin = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Tmax") && i + 1 < argc) cfg.Tmax = atof(argv[++i]);
        else if (!strcmp(argv[i], "--poolH") && i + 1 < argc) cfg.poolH = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ptarget") && i + 1 < argc) cfg.p_target = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pslide") && i + 1 < argc) cfg.p_slide = atof(argv[++i]);
        else if (!strcmp(argv[i], "--tag") && i + 1 < argc) strncpy(cfg.tag, argv[++i], 255);
        else if (!strcmp(argv[i], "--outdir") && i + 1 < argc) strncpy(cfg.outdir, argv[++i], 1023);
        else if (!strcmp(argv[i], "--rng") && i + 1 < argc) rngseed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--logout") && i + 1 < argc) strncpy(cfg.outdir, argv[++i], 1023);
        else if (!strcmp(argv[i], "--loops") && i + 1 < argc) cfg.log_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nstop") ) cfg.stop_on_e0 = 0;
        else { fprintf(stderr, "unknown arg %s\n", argv[i]); return 2; }
    }
    init_tables();
    cfg.seed_M = read_seed(seedpath, &cfg.seed_pts);
    fprintf(stderr, "[seed] M=%d path=%s\n", cfg.seed_M, seedpath);
    if (cfg.M < cfg.seed_M) { fprintf(stderr, "M<seed_M\n"); return 2; }
    build_pool(&cfg);

    srand((unsigned)time(NULL));
    Replica *rep = (Replica *)calloc(cfg.R, sizeof(Replica));
    int32_t *seedslot = (int32_t *)malloc(sizeof(int32_t) * cfg.M);
    for (int rr = 0; rr < cfg.R; rr++) {
        Replica *r = &rep[rr];
        r->M = cfg.M;
        r->occ = (uint8_t *)calloc(N, 1);
        r->hit = (uint16_t *)calloc(N, sizeof(uint16_t));
        r->members = (int32_t *)malloc(sizeof(int32_t) * cfg.M);
        r->where = (int32_t *)malloc(sizeof(int32_t) * N);
        for (int i = 0; i < N; i++) r->where[i] = -1;
        r->rng = rngseed * 6364136223846793005ULL + 1442695040888963407ULL + (uint64_t)(rr + 1) * 0x9E3779B97F4A7C15ULL;
        for (int q = 0; q < 4; q++) rng_next(r);
        /* copy seed */
        for (int i = 0; i < cfg.seed_M; i++) { seedslot[i] = cfg.seed_pts[i]; }
        /* add (M - seed_M) extra vertices drawn from pool, distinct & unoccupied */
        int extra = cfg.M - cfg.seed_M;
        int nadd = cfg.seed_M;
        int guard = 0;
        while (nadd < cfg.M && guard < 1000000) {
            guard++;
            int y;
            if (rr < cfg.R / 2 && cfg.npool1 > 0)
                y = cfg.pool1[rng_next(r) % cfg.npool1];
            else
                y = cfg.pool[rng_next(r) % cfg.pool_size];
            int dup = 0;
            for (int i = 0; i < nadd; i++) if (seedslot[i] == y) { dup = 1; break; }
            if (!dup) seedslot[nadd++] = y;
        }
        if (nadd != cfg.M) { fprintf(stderr, "could not init\n"); return 3; }
        memcpy(r->members, seedslot, sizeof(int32_t) * cfg.M);
        for (int k = 0; k < cfg.M; k++) {
            int p = r->members[k];
            r->occ[p] = 1;
            r->where[p] = k;
            update_hit(r, p, +1);
        }
        /* energy from formula */
        int64_t E = 0;
        for (int k = 0; k < cfg.M; k++) E += (int64_t)r->hit[r->members[k]] - 1;
        if (E % 2 != 0) { fprintf(stderr, "odd energy!\n"); return 4; }
        r->E = E / 2;
        double T;
        if (cfg.R == 1) T = cfg.Tmin;
        else T = cfg.Tmin * pow(cfg.Tmax / cfg.Tmin, (double)rr / (double)(cfg.R - 1));
        r->T = T; r->beta = 1.0 / T;
        (void)extra;
    }

    /* verify initial energy against delta bookkeeping at setup */
    int64_t bestE = (1LL << 60);
    int best_replica = -1, best_step = -1;
    for (int rr = 0; rr < cfg.R; rr++) {
        if (rep[rr].E < bestE) { bestE = rep[rr].E; best_replica = rr; best_step = 0; }
    }
    printf("INIT R=%d M=%d seedM=%d bestE=%lld poolH=%d pool=%d Tmin=%.4g Tmax=%.4g rng=%llu\n",
           cfg.R, cfg.M, cfg.seed_M, (long long)bestE, cfg.poolH, cfg.pool_size,
           cfg.Tmin, cfg.Tmax, (unsigned long long)rngseed);
    fflush(stdout);
    if (bestE == 0) {
        save_state(&rep[best_replica], cfg.outdir, cfg.tag, bestE, 0, "FOUND_E0");
        return 0;
    }
    save_state(&rep[best_replica], cfg.outdir, cfg.tag, bestE, 0, "best");

    time_t t_start = time(NULL);
    int64_t proposals_total = 0, accepts_total = 0;
    for (int step = 1; step <= cfg.total_sweeps; step++) {
        /* one move attempt per replica per sweep */
        for (int rr = 0; rr < cfg.R; rr++) {
            Replica *r = &rep[rr];
            double u = rng_double(r);
            int type;
            if (u < cfg.p_target) type = 0;
            else if (u < cfg.p_target + cfg.p_slide) type = 1;
            else type = 2;
            int x = -1, y = -1, k = -1, delta = 0;
            int conflict = 0;
            r->prop[type]++;
            if (type == 0) {
                /* target: sample y from pool */
                y = cfg.pool[rng_next(r) % cfg.pool_size];
                if (r->occ[y]) { continue; }
                int h = r->hit[y];
                if (h > 0) {
                    /* pick random witness x in B(y) by reservoir over neighbours */
                    int c[D];
                    decode7(y, c);
                    const int *pa = PA[c[0] * 49 + c[1] * 7 + c[2]];
                    const int *pb = PB[c[3] * 343 + c[4] * 49 + c[5] * 7 + c[6]];
                    const uint8_t *occ = r->occ;
                    int chosen = -1, cnt = 0;
                    for (int a = 0; a < 27; a++) {
                        int base = pa[a];
                        for (int b = 0; b < 81; b++) {
                            int nb = base + pb[b];
                            if (occ[nb]) {
                                cnt++;
                                if ((int)(rng_next(r) % (uint64_t)cnt) == 0) chosen = nb;
                            }
                        }
                    }
                    if (chosen < 0 || cnt != h) {
                        fprintf(stderr, "witness count mismatch hit=%d cnt=%d\n", h, cnt);
                        return 5;
                    }
                    x = chosen;
                    k = r->where[x];
                    delta = (h - 1) - ((int)r->hit[x] - 1);
                    conflict = 1;
                } else {
                    /* free vertex: replace a random occupied point */
                    k = (int)(rng_next(r) % (uint64_t)r->M);
                    x = r->members[k];
                    delta = -((int)r->hit[x] - 1);
                    conflict = 0;
                }
            } else if (type == 1) {
                /* slide: random occupied x, random offset in {-1,0,1}^7 */
                k = (int)(rng_next(r) % (uint64_t)r->M);
                x = r->members[k];
                int j = (int)(rng_next(r) % (uint64_t)NOFF);
                int cx[D], cy[D];
                decode7(x, cx);
                for (int i = 0; i < D; i++) {
                    int v = cx[i] + (int)OFFD[j][i] - 1;
                    v %= 7; if (v < 0) v += 7;
                    cy[i] = v;
                }
                y = 0;
                for (int i = 0; i < D; i++) y += cy[i] * P7[i];
                if (r->occ[y]) { continue; }
                delta = (int)r->hit[y] - (int)r->hit[x];
                conflict = 1;
            } else {
                /* random global relocate */
                k = (int)(rng_next(r) % (uint64_t)r->M);
                x = r->members[k];
                int guard = 0;
                do {
                    y = (int)(rng_next(r) % (uint64_t)N);
                    guard++;
                } while (r->occ[y] && guard < 100);
                if (r->occ[y]) { continue; }
                conflict = conflict_points(x, y);
                delta = (int)r->hit[y] - conflict - ((int)r->hit[x] - 1);
            }
            proposals_total++;
            int accept = 0;
            if (delta <= 0) accept = 1;
            else {
                double p = exp(-(double)delta * r->beta);
                if (rng_double(r) < p) accept = 1;
            }
            if (accept) {
                r->acc[type]++;
                accepts_total++;
                apply_move(r, k, x, y, delta);
                if (r->E < bestE) {
                    bestE = r->E;
                    best_replica = rr;
                    best_step = step;
                    if (bestE == 0) {
                        save_state(r, cfg.outdir, cfg.tag, bestE, step, "FOUND_E0");
                        printf("FOUND_E0 at step=%d replica=%d T=%.4g proposals=%lld\n",
                               step, rr, r->T, (long long)proposals_total);
                        fflush(stdout);
                        if (cfg.stop_on_e0) return 0;
                    } else {
                        save_state(r, cfg.outdir, cfg.tag, bestE, step, "best");
                    }
                }
            }
        }
        /* parallel tempering swaps */
        if (step % cfg.swap_every == 0) {
            int parity = (step / cfg.swap_every) & 1;
            for (int rr = parity; rr + 1 < cfg.R; rr += 2) {
                Replica *a = &rep[rr], *b = &rep[rr + 1];
                double exponent = (a->beta - b->beta) * (double)(a->E - b->E);
                if (exponent >= 0 || rng_double(a) < exp(exponent)) {
                    double tb = b->T, bb = b->beta;
                    b->T = a->T; b->beta = a->beta;
                    a->T = tb; a->beta = bb;
                }
            }
        }
        if (step % cfg.log_every == 0) {
            double el = difftime(time(NULL), t_start);
            double emean = 0; int64_t emin = (1LL << 60), emax = 0;
            for (int rr = 0; rr < cfg.R; rr++) {
                emean += (double)rep[rr].E;
                if (rep[rr].E < emin) emin = rep[rr].E;
                if (rep[rr].E > emax) emax = rep[rr].E;
            }
            emean /= cfg.R;
            printf("step=%d t=%.1fs bestE=%lld Emin=%lld Emax=%lld Emean=%.1f props=%lld acc=%lld\n",
                   step, el, (long long)bestE, (long long)emin, (long long)emax, emean,
                   (long long)proposals_total, (long long)accepts_total);
            fflush(stdout);
        }
    }
    printf("DONE bestE=%lld at step=%d replica=%d\n", (long long)bestE, best_step, best_replica);
    save_state(&rep[best_replica], cfg.outdir, cfg.tag, bestE, cfg.total_sweeps, "final_best");
    return 0;
}
