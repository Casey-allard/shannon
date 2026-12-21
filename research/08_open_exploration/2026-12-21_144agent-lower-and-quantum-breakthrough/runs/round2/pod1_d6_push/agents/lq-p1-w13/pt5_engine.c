/*
 * pt5_engine.c -- fast simulated annealing / parallel tempering over Z_7^5
 * independent sets (C_7^{boxtimes 5} zero-conflict codes), fixed M.
 *
 * State: occupancy of M points in Z_7^5 (N=16807, ball size 243).
 *   hit[v] = number of occupied points p with v in B(p)=p+{-1,0,1}^5
 *   E      = number of conflicting unordered pairs
 *          = (sum_{x in S} (hit[x]-1))/2
 * Move: relocate one occupied point x to an unoccupied point y;
 *   delta E = (hit[y] - conflict(x,y)) - (hit[x]-1).
 * Kernels:
 *   target : sample y from fixed pool of low-seed-hit vertices, take a random
 *            occupied witness x in B(y) (if any) and replace x by y.
 *   slide  : random occupied x, random non-zero offset in {-1,0,1}^5.
 *   random : random occupied x, uniform random unoccupied y.
 * Replicas on a geometric temperature ladder exchange temperature labels with
 * the parallel-tempering Metropolis rule.
 *
 * Build (temporary binary under /tmp):
 *   cc -O3 -march=native -o /tmp/lq-p1-w13-r2/pt5_engine pt5_engine.c -lm
 * Run:
 *   pt5_engine --seed <seeds/d5_M367.txt> --M 368 --R 48 --Tmin 0.08 --Tmax 3.0 \
 *              --sweeps 2000000 --poolH 3 --tag d5a --outdir <abs dir> --rng 123
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define D 5
#define N 16807
#define NOFF 243

static int P7[D];
static signed char OFFS[NOFF][D];    /* offsets -1,0,1, row 0 = zero */
static uint16_t NBR[N * NOFF];       /* neighbor vertex indices (uint16) */

static void init_tables(void) {
    P7[0] = 1;
    for (int i = 1; i < D; i++) P7[i] = P7[i - 1] * 7;
    /* generate offsets with zero first */
    int j = 1;
    for (int t = 0; t < NOFF; t++) {
        int tmp = t;
        signed char o[D];
        for (int i = 0; i < D; i++) { o[i] = (signed char)((tmp % 3) - 1); tmp /= 3; }
        if (o[0] == 0 && o[1] == 0 && o[2] == 0 && o[3] == 0 && o[4] == 0) {
            for (int i = 0; i < D; i++) OFFS[0][i] = 0;
        } else {
            for (int i = 0; i < D; i++) OFFS[j][i] = o[i];
            j++;
        }
    }
    for (int p = 0; p < N; p++) {
        int c[D];
        int tmp = p;
        for (int i = 0; i < D; i++) { c[i] = tmp % 7; tmp /= 7; }
        uint16_t *row = &NBR[p * NOFF];
        for (int t = 0; t < NOFF; t++) {
            int idx = 0;
            for (int i = 0; i < D; i++) {
                int v = c[i] + OFFS[t][i];
                if (v < 0) v += 7; else if (v > 6) v -= 7;
                idx += v * P7[i];
            }
            row[t] = (uint16_t)idx;
        }
    }
}

typedef struct {
    uint8_t *occ;
    uint16_t *hit;
    int32_t *members;
    int32_t *where;
    int32_t M;
    int64_t E;
    double T, beta;
    uint64_t rng;
    int64_t prop[3], acc[3];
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

static inline void update_hit(Replica *r, int p, int delta) {
    const uint16_t *row = &NBR[p * NOFF];
    uint16_t *hit = r->hit;
    if (delta > 0) {
        for (int t = 0; t < NOFF; t++) hit[row[t]] += 1;
    } else {
        for (int t = 0; t < NOFF; t++) hit[row[t]] -= 1;
    }
}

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
    long long total_sweeps;
    double Tmin, Tmax, p_target, p_slide;
    int pool_size, npool1;
    int32_t *pool, *pool1;
    int32_t *seed_pts;
    int seed_M;
    char outdir[1024], tag[256];
    int stop_on_e0;
    int log_every, swap_every;
} Config;

static void save_state(Replica *r, const char *outdir, const char *tag,
                       int64_t E, long long step, const char *suffix) {
    char path[1400];
    snprintf(path, sizeof(path), "%s/%s_%s_E%lld_step%lld.txt", outdir, tag, suffix,
             (long long)E, (long long)step);
    FILE *f = fopen(path, "w");
    if (!f) { perror("save_state"); return; }
    for (int k = 0; k < r->M; k++) {
        int p = r->members[k];
        int c[D];
        for (int i = 0; i < D; i++) { c[i] = p % 7; p /= 7; }
        for (int i = 0; i < D; i++) fprintf(f, "%d%c", c[i], i + 1 < D ? ' ' : '\n');
    }
    fclose(f);
    printf("SAVED %s E=%lld step=%lld path=%s\n", suffix, (long long)E, (long long)step, path);
    fflush(stdout);
}

static void build_pool(Config *cfg) {
    uint16_t *hit = (uint16_t *)calloc(N, sizeof(uint16_t));
    uint8_t *occ = (uint8_t *)calloc(N, 1);
    Replica tmp; memset(&tmp, 0, sizeof(tmp));
    tmp.occ = occ; tmp.hit = hit;
    for (int i = 0; i < cfg->seed_M; i++) { occ[cfg->seed_pts[i]] = 1; update_hit(&tmp, cfg->seed_pts[i], +1); }
    int cnt = 0, cnt1 = 0;
    for (int v = 0; v < N; v++) if (!occ[v] && hit[v] <= cfg->poolH) cnt++;
    for (int v = 0; v < N; v++) if (!occ[v] && hit[v] == 1) cnt1++;
    cfg->pool_size = cnt; cfg->npool1 = cnt1;
    cfg->pool = (int32_t *)malloc(sizeof(int32_t) * (cnt > 0 ? cnt : 1));
    cfg->pool1 = (int32_t *)malloc(sizeof(int32_t) * (cnt1 > 0 ? cnt1 : 1));
    int j = 0, j1 = 0;
    for (int v = 0; v < N; v++) if (!occ[v] && hit[v] <= cfg->poolH) cfg->pool[j++] = v;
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
        int idx = 0, vals[D];
        for (int i = 0; i < D; i++) { vals[i] = (int)strtol(s, &s, 10); idx += vals[i] * P7[i]; }
        if (n == cap) { cap *= 2; arr = (int32_t *)realloc(arr, sizeof(int32_t) * cap); }
        arr[n++] = idx;
    }
    fclose(f);
    *out = arr;
    return n;
}

int main(int argc, char **argv) {
    Config cfg; memset(&cfg, 0, sizeof(cfg));
    char seedpath[1024] = "";
    cfg.M = 368; cfg.R = 48; cfg.poolH = 3; cfg.total_sweeps = 1000000;
    cfg.Tmin = 0.08; cfg.Tmax = 3.0; cfg.p_target = 0.70; cfg.p_slide = 0.15;
    cfg.stop_on_e0 = 1; cfg.log_every = 10000; cfg.swap_every = 1;
    uint64_t rngseed = 12345ULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--seed") && i + 1 < argc) strcpy(seedpath, argv[++i]);
        else if (!strcmp(argv[i], "--M") && i + 1 < argc) cfg.M = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--R") && i + 1 < argc) cfg.R = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--sweeps") && i + 1 < argc) cfg.total_sweeps = atoll(argv[++i]);
        else if (!strcmp(argv[i], "--Tmin") && i + 1 < argc) cfg.Tmin = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Tmax") && i + 1 < argc) cfg.Tmax = atof(argv[++i]);
        else if (!strcmp(argv[i], "--poolH") && i + 1 < argc) cfg.poolH = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ptarget") && i + 1 < argc) cfg.p_target = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pslide") && i + 1 < argc) cfg.p_slide = atof(argv[++i]);
        else if (!strcmp(argv[i], "--tag") && i + 1 < argc) strncpy(cfg.tag, argv[++i], 255);
        else if (!strcmp(argv[i], "--outdir") && i + 1 < argc) strncpy(cfg.outdir, argv[++i], 1023);
        else if (!strcmp(argv[i], "--rng") && i + 1 < argc) rngseed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--loops") && i + 1 < argc) cfg.log_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nstop")) cfg.stop_on_e0 = 0;
        else { fprintf(stderr, "unknown arg %s\n", argv[i]); return 2; }
    }
    init_tables();
    cfg.seed_M = read_seed(seedpath, &cfg.seed_pts);
    if (cfg.M < cfg.seed_M) { fprintf(stderr, "M<seed_M\n"); return 2; }
    fprintf(stderr, "[seed] M=%d path=%s\n", cfg.seed_M, seedpath);
    build_pool(&cfg);
    Replica *rep = (Replica *)calloc(cfg.R, sizeof(Replica));
    int32_t *slot = (int32_t *)malloc(sizeof(int32_t) * cfg.M);
    for (int rr = 0; rr < cfg.R; rr++) {
        Replica *r = &rep[rr];
        r->M = cfg.M;
        r->occ = (uint8_t *)calloc(N, 1);
        r->hit = (uint16_t *)calloc(N, sizeof(uint16_t));
        r->members = (int32_t *)malloc(sizeof(int32_t) * cfg.M);
        r->where = (int32_t *)malloc(sizeof(int32_t) * N);
        for (int i = 0; i < N; i++) r->where[i] = -1;
        r->rng = rngseed * 6364136223846793005ULL + 1442695040888963407ULL +
                 (uint64_t)(rr + 1) * 0x9E3779B97F4A7C15ULL;
        for (int q = 0; q < 4; q++) rng_next(r);
        for (int i = 0; i < cfg.seed_M; i++) slot[i] = cfg.seed_pts[i];
        int nadd = cfg.seed_M, guard = 0;
        while (nadd < cfg.M && guard < 1000000) {
            guard++;
            int y;
            if (rr < cfg.R / 2 && cfg.npool1 > 0) y = cfg.pool1[rng_next(r) % cfg.npool1];
            else y = cfg.pool[rng_next(r) % cfg.pool_size];
            int dup = 0;
            for (int i = 0; i < nadd; i++) if (slot[i] == y) { dup = 1; break; }
            if (!dup) slot[nadd++] = y;
        }
        if (nadd != cfg.M) { fprintf(stderr, "could not init\n"); return 3; }
        memcpy(r->members, slot, sizeof(int32_t) * cfg.M);
        for (int k = 0; k < cfg.M; k++) {
            int p = r->members[k];
            r->occ[p] = 1; r->where[p] = k; update_hit(r, p, +1);
        }
        int64_t E = 0;
        for (int k = 0; k < cfg.M; k++) E += (int64_t)r->hit[r->members[k]] - 1;
        if (E % 2) { fprintf(stderr, "odd energy!\n"); return 4; }
        r->E = E / 2;
        double T = (cfg.R == 1) ? cfg.Tmin :
            cfg.Tmin * pow(cfg.Tmax / cfg.Tmin, (double)rr / (double)(cfg.R - 1));
        r->T = T; r->beta = 1.0 / T;
    }
    int64_t bestE = (1LL << 60);
    int best_replica = -1; long long best_step = -1;
    for (int rr = 0; rr < cfg.R; rr++)
        if (rep[rr].E < bestE) { bestE = rep[rr].E; best_replica = rr; best_step = 0; }
    printf("INIT R=%d M=%d seedM=%d bestE=%lld poolH=%d pool=%d pool1=%d Tmin=%.4g Tmax=%.4g rng=%llu\n",
           cfg.R, cfg.M, cfg.seed_M, (long long)bestE, cfg.poolH, cfg.pool_size,
           cfg.npool1, cfg.Tmin, cfg.Tmax, (unsigned long long)rngseed);
    fflush(stdout);
    if (bestE == 0) {
        save_state(&rep[best_replica], cfg.outdir, cfg.tag, bestE, 0, "FOUND_E0");
        return 0;
    }
    save_state(&rep[best_replica], cfg.outdir, cfg.tag, bestE, 0, "best");

    time_t t_start = time(NULL);
    int64_t props = 0, accs = 0;
    for (long long step = 1; step <= cfg.total_sweeps; step++) {
        for (int rr = 0; rr < cfg.R; rr++) {
            Replica *r = &rep[rr];
            double u = rng_double(r);
            int type;
            if (u < cfg.p_target) type = 0;
            else if (u < cfg.p_target + cfg.p_slide) type = 1;
            else type = 2;
            int x = -1, y = -1, k = -1, delta = 0, conflict = 0;
            r->prop[type]++;
            if (type == 0) {
                y = cfg.pool[rng_next(r) % cfg.pool_size];
                if (r->occ[y]) continue;
                int h = r->hit[y];
                if (h > 0) {
                    int chosen = -1, cnt = 0;
                    const uint16_t *row = &NBR[y * NOFF];
                    for (int t = 0; t < NOFF; t++) {
                        int nb = row[t];
                        if (r->occ[nb]) {
                            cnt++;
                            if ((int)(rng_next(r) % (uint64_t)cnt) == 0) chosen = nb;
                        }
                    }
                    if (chosen < 0 || cnt != h) {
                        fprintf(stderr, "witness count mismatch hit=%d cnt=%d\n", h, cnt);
                        return 5;
                    }
                    x = chosen; k = r->where[x];
                    delta = (h - 1) - ((int)r->hit[x] - 1);
                    conflict = 1;
                } else {
                    k = (int)(rng_next(r) % (uint64_t)r->M);
                    x = r->members[k];
                    delta = -((int)r->hit[x] - 1);
                    conflict = 0;
                }
            } else if (type == 1) {
                k = (int)(rng_next(r) % (uint64_t)r->M);
                x = r->members[k];
                int j = 1 + (int)(rng_next(r) % (uint64_t)(NOFF - 1));
                y = NBR[x * NOFF + j];
                if (r->occ[y]) continue;
                delta = (int)r->hit[y] - (int)r->hit[x];
                conflict = 1;
            } else {
                k = (int)(rng_next(r) % (uint64_t)r->M);
                x = r->members[k];
                int guard = 0;
                do { y = (int)(rng_next(r) % (uint64_t)N); guard++; } while (r->occ[y] && guard < 100);
                if (r->occ[y]) continue;
                conflict = conflict_points(x, y);
                delta = (int)r->hit[y] - conflict - ((int)r->hit[x] - 1);
            }
            props++;
            int accept = 0;
            if (delta <= 0) accept = 1;
            else if (rng_double(r) < exp(-(double)delta * r->beta)) accept = 1;
            if (accept) {
                r->acc[type]++; accs++;
                apply_move(r, k, x, y, delta);
                if (r->E < bestE) {
                    bestE = r->E; best_replica = rr; best_step = step;
                    if (bestE == 0) {
                        save_state(r, cfg.outdir, cfg.tag, bestE, step, "FOUND_E0");
                        printf("FOUND_E0 step=%lld replica=%d T=%.4g proposals=%lld\n",
                               step, rr, r->T, (long long)props);
                        fflush(stdout);
                        if (cfg.stop_on_e0) return 0;
                    } else {
                        save_state(r, cfg.outdir, cfg.tag, bestE, step, "best");
                    }
                }
            }
        }
        if (step % cfg.swap_every == 0) {
            int parity = (int)((step / cfg.swap_every) & 1);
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
            printf("step=%lld t=%.1fs bestE=%lld Emin=%lld Emax=%lld Emean=%.1f props=%lld acc=%lld\n",
                   step, el, (long long)bestE, (long long)emin, (long long)emax, emean,
                   (long long)props, (long long)accs);
            fflush(stdout);
        }
    }
    printf("DONE bestE=%lld at step=%lld replica=%d\n", (long long)bestE, best_step, best_replica);
    save_state(&rep[best_replica], cfg.outdir, cfg.tag, bestE, cfg.total_sweeps, "final_best");
    return 0;
}
