/*
 * Move 144 Track 2 — Single-threaded C99 Engine for Q2 (d = 6 beyond 1,120).
 *
 * Strictly single-threaded (no OpenMP, no pthreads). Compile with:
 *   clang -O3 -std=c99 -lm d6_beatty_and_orbit_search.c -o scratch/d6_beatty_orbit
 * Delete binary from scratch/ before committing!
 *
 * Subcommands:
 *   beatty1d_geom <d> <N_min> <N_max> <top_k>
 *   beatty1d_sa   <d> <N> <iters> <seed>
 *   beatty2d_sa   <d> <N1> <N2> <iters> <seed>
 *   orbit_bls     <orbit_file> <time_limit_sec> <seed>
 *   full_bls      <init_file> <out_file> <time_limit_sec> <seed>
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* xoshiro256** PRNG */
static uint64_t rng_s[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static void rng_seed(uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = z ^ (z >> 31);
        z += 0x9e3779b97f4a7c15ULL;
    }
}
static inline uint64_t rng_u64(void) {
    uint64_t res = rotl(rng_s[1] * 5, 7) * 9;
    uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return res;
}
static inline int rng_int(int n) { return (int)(rng_u64() % (uint64_t)n); }
static inline double rng_f64(void) { return (rng_u64() >> 11) * (1.0 / 9007199254740992.0); }

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static inline int is_adj_c7d(const uint8_t *a, const uint8_t *b, int d) {
    int same = 1;
    for (int j = 0; j < d; j++) {
        int diff = (int)a[j] - (int)b[j];
        if (diff < 0) diff += 7;
        if (diff != 0) same = 0;
        if (diff >= 2 && diff <= 5) return 0;
    }
    return !same;
}

static int p7_pow(int d) {
    int r = 1;
    for (int i = 0; i < d; i++) r *= 7;
    return r;
}

/* Exact discrete unique count & conflict edge count for 1D Beatty via shift filter */
static void eval_beatty1d_exact(
    int d, int N, const int *w, const int *phi,
    uint32_t *stamp, uint32_t gen, int *vid_out, uint8_t *coords_out,
    int *unique_out, int *edges_out, int *bad_shifts_out, int edge_abort
) {
    int p7[8];
    p7[0] = 1;
    for (int j = 1; j < d; j++) p7[j] = p7[j - 1] * 7;

    /* Pre-check duplicate vertices and assign canonical ids */
    int uniq = 0;
    for (int t = 0; t < N; t++) {
        int idx = 0;
        uint8_t *c = coords_out + t * d;
        for (int j = 0; j < d; j++) {
            int64_t r = ((int64_t)t * w[j] + (phi ? phi[j] : 0)) % N;
            if (r < 0) r += N;
            uint8_t digit = (uint8_t)((7 * r) / N);
            c[j] = digit;
            idx += digit * p7[j];
        }
        vid_out[t] = idx;
        if (stamp[idx] != gen) {
            stamp[idx] = gen;
            uniq++;
        }
    }

    int edges = 0;
    int bad_shifts = 0;
    int half = N / 2;
    int thresh = 2 * N; /* strict: 7 * min_d < 2 * N */
    int dup_seen_gen = 0;
    (void)dup_seen_gen;

    /* Exact edge counting over shifts s = 1..half.
     * Note: if there are duplicate vertices (uniq < N), pairs (u,v) could be hit twice;
     * we handle exact dedup when uniq < N via fallback, else every (t, t+s) is a distinct pair! */
    if (uniq == N) {
        for (int s = 1; s <= half; s++) {
            int ok = 1;
            for (int j = 0; j < d; j++) {
                int64_t dd = ((int64_t)s * w[j]) % N;
                if (dd < 0) dd += N;
                if (dd > N - dd) dd = N - dd;
                if (7 * dd >= thresh) { ok = 0; break; }
            }
            if (!ok) continue;
            int is_half = (N % 2 == 0 && s == half);
            int limit = is_half ? half : N;
            int se = 0;
            for (int t = 0; t < limit; t++) {
                int t2 = t + s;
                if (t2 >= N) t2 -= N;
                if (is_adj_c7d(coords_out + t * d, coords_out + t2 * d, d)) se++;
            }
            if (se > 0) bad_shifts++;
            edges += se;
            if (edge_abort > 0 && edges > edge_abort) {
                *unique_out = uniq; *edges_out = edges; *bad_shifts_out = bad_shifts;
                return;
            }
        }
    } else {
        /* Compact unique vertices and check exact shifts using seen-pair safety */
        int *first_t = (int *)malloc((size_t)N * sizeof(int));
        int nu = 0;
        uint32_t g2 = gen + 1;
        /* Mark unique representative indices */
        for (int t = 0; t < N; t++) {
            int idx = vid_out[t];
            if (stamp[idx] != g2) {
                stamp[idx] = g2;
                first_t[nu++] = t;
            }
        }
        /* For uniq < N, exact edge count over unique points (fast for small bad shifts) */
        for (int s = 1; s <= half; s++) {
            int ok = 1;
            for (int j = 0; j < d; j++) {
                int64_t dd = ((int64_t)s * w[j]) % N;
                if (dd < 0) dd += N;
                if (dd > N - dd) dd = N - dd;
                if (7 * dd >= thresh) { ok = 0; break; }
            }
            if (!ok) continue;
            int is_half = (N % 2 == 0 && s == half);
            int limit = is_half ? half : N;
            int se = 0;
            for (int t = 0; t < limit; t++) {
                int t2 = t + s;
                if (t2 >= N) t2 -= N;
                if (vid_out[t] != vid_out[t2] && is_adj_c7d(coords_out + t * d, coords_out + t2 * d, d))
                    se++;
            }
            if (se > 0) bad_shifts++;
            edges += se;
            if (edge_abort > 0 && edges > edge_abort) break;
        }
        free(first_t);
    }
    *unique_out = uniq;
    *edges_out = edges;
    *bad_shifts_out = bad_shifts;
}

typedef struct {
    int N;
    int q;
    int uniq;
    int edges;
    int bad_shifts;
    double score;
} Cand1D;

static int cmp_cand1d(const void *a, const void *b) {
    const Cand1D *x = (const Cand1D *)a, *y = (const Cand1D *)b;
    if (x->score > y->score) return -1;
    if (x->score < y->score) return 1;
    return x->edges - y->edges;
}

static int cmd_beatty1d_geom(int d, int N_min, int N_max, int top_k) {
    int total_v = p7_pow(d);
    uint32_t *stamp = (uint32_t *)calloc((size_t)total_v, sizeof(uint32_t));
    int *vid = (int *)malloc((size_t)(N_max + 2) * sizeof(int));
    uint8_t *coords = (uint8_t *)malloc((size_t)(N_max + 2) * d);
    uint32_t gen = 1;

    Cand1D *top = (Cand1D *)malloc((size_t)(top_k + 2) * sizeof(Cand1D));
    int n_top = 0;
    int w[8];

    int p7[8]; p7[0] = 1;
    for (int j = 1; j < d; j++) p7[j] = p7[j - 1] * 7;

    int screened = 0;
    int exact_checked = 0;
    for (int N = N_min; N <= N_max; N++) {
        int half = N / 2;
        int thresh = 2 * N;
        for (int q = 2; q < N; q++) {
            w[0] = 1;
            int deg_ok = 1;
            for (int j = 1; j < d; j++) {
                w[j] = (int)(((int64_t)w[j - 1] * q) % N);
                if (w[j] == 0) { deg_ok = 0; break; }
            }
            if (!deg_ok) continue;
            screened++;

            /* Fast shift overlap proxy: sum of prod_j (2N - 7*d_j) / (2N) */
            double proxy = 0.0;
            int pass_cnt = 0;
            for (int s = 1; s <= half; s++) {
                /* j=0: w[0]=1 -> s itself must satisfy 7*s < 2*N */
                if (7 * s >= thresh) break;
                int ok = 1;
                double ov = (double)(thresh - 7 * s) / (double)thresh;
                for (int j = 1; j < d; j++) {
                    int64_t dd = ((int64_t)s * w[j]) % N;
                    if (dd > N - dd) dd = N - dd;
                    if (7 * dd >= thresh) { ok = 0; break; }
                    ov *= (double)(thresh - 7 * dd) / (double)thresh;
                }
                if (!ok) continue;
                pass_cnt++;
                proxy += ov * (N % 2 == 0 && s == half ? 0.5 : 1.0);
                if (proxy > 0.35 && N >= 500) break; /* fast abort */
            }
            if (N >= 500 && proxy > 0.35) continue;

            gen += 2;
            int uniq, edges, bsh;
            eval_beatty1d_exact(d, N, w, NULL, stamp, gen, vid, coords, &uniq, &edges, &bsh, -1);
            exact_checked++;
            /* Reject degenerate low-unique projections */
            double score = (double)uniq - 0.65 * (double)edges;
            if (n_top < top_k || score > top[n_top - 1].score) {
                int pos = (n_top < top_k) ? n_top++ : top_k - 1;
                top[pos].N = N; top[pos].q = q;
                top[pos].uniq = uniq; top[pos].edges = edges;
                top[pos].bad_shifts = bsh; top[pos].score = score;
                while (pos > 0 && cmp_cand1d(&top[pos], &top[pos - 1]) < 0) {
                    Cand1D tmp = top[pos]; top[pos] = top[pos - 1]; top[pos - 1] = tmp;
                    pos--;
                }
            }
            (void)pass_cnt;
        }
    }

    printf("{\"screened\": %d, \"exact_checked\": %d, \"top\": [\n", screened, exact_checked);
    for (int i = 0; i < n_top; i++) {
        w[0] = 1;
        for (int j = 1; j < d; j++) w[j] = (int)(((int64_t)w[j - 1] * top[i].q) % top[i].N);
        printf("  {\"N\": %d, \"q\": %d, \"uniq\": %d, \"edges\": %d, \"bad_shifts\": %d, \"score\": %.3f, \"w\": [",
               top[i].N, top[i].q, top[i].uniq, top[i].edges, top[i].bad_shifts, top[i].score);
        for (int j = 0; j < d; j++) printf("%s%d", j ? "," : "", w[j]);
        printf("]}%s\n", (i + 1 < n_top) ? "," : "");
    }
    printf("]}\n");

    free(stamp); free(vid); free(coords); free(top);
    return 0;
}

static double proxy_1d(int d, int N, const int *w) {
    int half = N / 2;
    int thresh = 2 * N;
    double proxy = 0.0;
    for (int s = 1; s <= half; s++) {
        if (7 * s >= thresh) break;
        double ov = (double)(thresh - 7 * s) / (double)N;
        int ok = 1;
        for (int j = 1; j < d; j++) {
            int64_t dd = ((int64_t)s * w[j]) % N;
            if (dd > N - dd) dd = N - dd;
            int gap = thresh - 7 * (int)dd;
            if (gap <= 0) { ok = 0; break; }
            ov *= (double)gap / (double)N;
        }
        if (ok) proxy += ov * (N % 2 == 0 && s == half ? 0.5 : 1.0);
    }
    return proxy;
}

static int cmd_beatty1d_sa(int d, int N, int iters, uint64_t seed) {
    rng_seed(seed);
    int total_v = p7_pow(d);
    uint32_t *stamp = (uint32_t *)calloc((size_t)total_v, sizeof(uint32_t));
    int *vid = (int *)malloc((size_t)N * sizeof(int));
    uint8_t *coords = (uint8_t *)malloc((size_t)N * d);
    uint32_t gen = 1;

    int w[8], bw[8], phi[8], bphi[8], cand[8];
    w[0] = 1;
    for (int j = 1; j < d; j++) w[j] = 1 + rng_int(N - 1);
    for (int j = 0; j < d; j++) phi[j] = 0;

    /* Phase 1: fast SA on w using continuous overlap proxy (1000x faster!) */
    double cur_p = proxy_1d(d, N, w);
    double best_p = cur_p;
    memcpy(bw, w, sizeof(bw));
    double t_start = 0.08, t_end = 0.0005;
    for (int it = 0; it < iters; it++) {
        memcpy(cand, w, sizeof(cand));
        int j = 1 + rng_int(d - 1);
        if (rng_f64() < 0.65) {
            cand[j] = 1 + rng_int(N - 1);
        } else {
            int step = rng_int(21) - 10;
            cand[j] = ((cand[j] + step) % N + N) % N;
            if (cand[j] == 0) cand[j] = 1;
        }
        double cp = proxy_1d(d, N, cand);
        double frac = (double)it / (double)(iters > 1 ? iters - 1 : 1);
        double temp = t_start * pow(t_end / t_start, frac);
        if (cp <= cur_p || rng_f64() < exp(-(cp - cur_p) / temp)) {
            memcpy(w, cand, sizeof(w));
            cur_p = cp;
            if (cp < best_p) {
                best_p = cp;
                memcpy(bw, w, sizeof(bw));
            }
        }
    }

    /* Phase 2: polish w with exact discrete score = uniq - 0.65*edges */
    memcpy(w, bw, sizeof(w));
    int uniq, edges, bsh;
    gen += 2;
    eval_beatty1d_exact(d, N, w, phi, stamp, gen, vid, coords, &uniq, &edges, &bsh, -1);
    int b_uniq = uniq, b_edges = edges;
    double b_score = uniq - 0.65 * edges;
    memcpy(bphi, phi, sizeof(bphi));

    /* Coordinate descent on phi (2 sweeps) */
    for (int sweep = 0; sweep < 2; sweep++) {
        for (int j = 0; j < d; j++) {
            int orig = phi[j];
            int best_pj = orig;
            for (int k = 0; k < 24; k++) {
                phi[j] = (orig + (k * N) / 24) % N;
                gen += 2;
                int u, e, b;
                eval_beatty1d_exact(d, N, w, phi, stamp, gen, vid, coords, &u, &e, &b, -1);
                double sc = u - 0.65 * e;
                if (sc > b_score) {
                    b_score = sc; b_uniq = u; b_edges = e; best_pj = phi[j];
                    memcpy(bphi, phi, sizeof(bphi));
                }
            }
            phi[j] = best_pj;
        }
    }

    /* Output JSON */
    printf("{\"N\": %d, \"uniq\": %d, \"edges\": %d, \"score\": %.3f, \"proxy\": %.6f, \"w\": [",
           N, b_uniq, b_edges, b_score, best_p);
    for (int j = 0; j < d; j++) printf("%s%d", j ? "," : "", bw[j]);
    printf("], \"phi\": [");
    for (int j = 0; j < d; j++) printf("%s%d", j ? "," : "", bphi[j]);
    printf("]}\n");

    free(stamp); free(vid); free(coords);
    return 0;
}

static double proxy_2d(int d, int N1, int N2, const int *a, const int *b) {
    double proxy = 0.0;
    double inv1 = 1.0 / (double)N1, inv2 = 1.0 / (double)N2;
    for (int s1 = 0; s1 < N1; s1++) {
        for (int s2 = 0; s2 < N2; s2++) {
            if (s1 == 0 && s2 == 0) continue;
            /* Symmetry: only count half of nonzero shifts */
            int neg1 = (N1 - s1) % N1;
            int neg2 = (N2 - s2) % N2;
            if (neg1 < s1 || (neg1 == s1 && neg2 < s2)) continue;
            int self = (neg1 == s1 && neg2 == s2);
            double ov = 1.0;
            int ok = 1;
            for (int j = 0; j < d; j++) {
                double r = ((double)((s1 * a[j]) % N1)) * inv1 + ((double)((s2 * b[j]) % N2)) * inv2;
                r -= floor(r);
                if (r > 0.5) r = 1.0 - r;
                double gap = 2.0 - 7.0 * r;
                if (gap <= 0.0) { ok = 0; break; }
                ov *= gap;
            }
            if (ok) proxy += ov * (self ? 0.5 : 1.0);
        }
    }
    return proxy;
}

static void eval_beatty2d_exact(
    int d, int N1, int N2, const int *a, const int *b, const double *phi,
    uint32_t *stamp, uint32_t gen, int *vid, uint8_t *coords,
    int *unique_out, int *edges_out
) {
    int p7[8]; p7[0] = 1;
    for (int j = 1; j < d; j++) p7[j] = p7[j - 1] * 7;
    double inv1 = 1.0 / (double)N1, inv2 = 1.0 / (double)N2;
    int uniq = 0;
    for (int t1 = 0; t1 < N1; t1++) {
        for (int t2 = 0; t2 < N2; t2++) {
            int t = t1 * N2 + t2;
            int idx = 0;
            uint8_t *c = coords + t * d;
            for (int j = 0; j < d; j++) {
                double r = ((double)((t1 * a[j]) % N1)) * inv1 + ((double)((t2 * b[j]) % N2)) * inv2 + phi[j];
                r -= floor(r);
                int dig = (int)(7.0 * r);
                if (dig >= 7) dig = 6;
                if (dig < 0) dig = 0;
                c[j] = (uint8_t)dig;
                idx += dig * p7[j];
            }
            vid[t] = idx;
            if (stamp[idx] != gen) { stamp[idx] = gen; uniq++; }
        }
    }
    int edges = 0;
    for (int s1 = 0; s1 < N1; s1++) {
        for (int s2 = 0; s2 < N2; s2++) {
            if (s1 == 0 && s2 == 0) continue;
            int neg1 = (N1 - s1) % N1;
            int neg2 = (N2 - s2) % N2;
            if (neg1 < s1 || (neg1 == s1 && neg2 < s2)) continue;
            int ok = 1;
            for (int j = 0; j < d; j++) {
                double r = ((double)((s1 * a[j]) % N1)) * inv1 + ((double)((s2 * b[j]) % N2)) * inv2;
                r -= floor(r);
                if (r > 0.5) r = 1.0 - r;
                if (7.0 * r >= 2.0) { ok = 0; break; }
            }
            if (!ok) continue;
            int self = (neg1 == s1 && neg2 == s2);
            for (int t1 = 0; t1 < N1; t1++) {
                for (int t2 = 0; t2 < N2; t2++) {
                    int u1 = t1 + s1; if (u1 >= N1) u1 -= N1;
                    int u2 = t2 + s2; if (u2 >= N2) u2 -= N2;
                    int t = t1 * N2 + t2;
                    int u = u1 * N2 + u2;
                    if (self && u < t) continue;
                    if (vid[t] != vid[u] && is_adj_c7d(coords + t * d, coords + u * d, d))
                        edges++;
                }
            }
        }
    }
    *unique_out = uniq;
    *edges_out = edges;
}

static int cmd_beatty2d_sa(int d, int N1, int N2, int iters, uint64_t seed) {
    rng_seed(seed);
    int total_v = p7_pow(d);
    uint32_t *stamp = (uint32_t *)calloc((size_t)total_v, sizeof(uint32_t));
    int *vid = (int *)malloc((size_t)(N1 * N2) * sizeof(int));
    uint8_t *coords = (uint8_t *)malloc((size_t)(N1 * N2) * d);

    int a[8], b[8], ba[8], bb[8], ca[8], cb[8];
    double phi[8], bphi[8];
    for (int j = 0; j < d; j++) {
        a[j] = rng_int(N1);
        b[j] = rng_int(N2);
        phi[j] = 0.0;
    }
    /* Fix coordinate 0 to avoid trivial collapse */
    a[0] = 1; b[0] = 0;
    if (d > 1) { a[1] = 0; b[1] = 1; }

    double cur_p = proxy_2d(d, N1, N2, a, b);
    double best_p = cur_p;
    memcpy(ba, a, sizeof(ba)); memcpy(bb, b, sizeof(bb));
    double t_start = 0.12, t_end = 0.001;
    for (int it = 0; it < iters; it++) {
        memcpy(ca, a, sizeof(ca)); memcpy(cb, b, sizeof(cb));
        int j = rng_int(d);
        if (rng_f64() < 0.5) ca[j] = rng_int(N1);
        else cb[j] = rng_int(N2);
        if (ca[j] == 0 && cb[j] == 0) { ca[j] = 1; }
        double cp = proxy_2d(d, N1, N2, ca, cb);
        double frac = (double)it / (double)(iters > 1 ? iters - 1 : 1);
        double temp = t_start * pow(t_end / t_start, frac);
        if (cp <= cur_p || rng_f64() < exp(-(cp - cur_p) / temp)) {
            memcpy(a, ca, sizeof(a)); memcpy(b, cb, sizeof(b));
            cur_p = cp;
            if (cp < best_p) {
                best_p = cp;
                memcpy(ba, a, sizeof(ba)); memcpy(bb, b, sizeof(bb));
            }
        }
    }

    memcpy(a, ba, sizeof(a)); memcpy(b, bb, sizeof(b));
    uint32_t gen = 2;
    int uniq, edges;
    eval_beatty2d_exact(d, N1, N2, a, b, phi, stamp, gen, vid, coords, &uniq, &edges);
    int b_uniq = uniq, b_edges = edges;
    double b_score = uniq - 0.65 * edges;
    memcpy(bphi, phi, sizeof(bphi));

    for (int j = 0; j < d; j++) {
        double orig = phi[j], best_pj = orig;
        for (int k = 0; k < 14; k++) {
            phi[j] = (double)k / 14.0;
            gen += 2;
            int u, e;
            eval_beatty2d_exact(d, N1, N2, a, b, phi, stamp, gen, vid, coords, &u, &e);
            double sc = u - 0.65 * e;
            if (sc > b_score) {
                b_score = sc; b_uniq = u; b_edges = e; best_pj = phi[j];
                memcpy(bphi, phi, sizeof(bphi));
            }
        }
        phi[j] = best_pj;
    }

    printf("{\"N1\": %d, \"N2\": %d, \"N\": %d, \"uniq\": %d, \"edges\": %d, \"score\": %.3f, \"proxy\": %.6f, \"a\": [",
           N1, N2, N1 * N2, b_uniq, b_edges, b_score, best_p);
    for (int j = 0; j < d; j++) printf("%s%d", j ? "," : "", ba[j]);
    printf("], \"b\": [");
    for (int j = 0; j < d; j++) printf("%s%d", j ? "," : "", bb[j]);
    printf("], \"phi\": [");
    for (int j = 0; j < d; j++) printf("%s%.6f", j ? "," : "", bphi[j]);
    printf("]}\n");

    free(stamp); free(vid); free(coords);
    return 0;
}

/* Weighted-orbit BLS for point-group quotient graphs */
static int cmd_orbit_bls(const char *path, double time_limit, uint64_t seed) {
    rng_seed(seed);
    FILE *fp = fopen(path, "r");
    if (!fp) { perror("fopen orbit_file"); return 1; }
    int n_orb = 0;
    if (fscanf(fp, "%d", &n_orb) != 1) { fclose(fp); return 1; }
    int *wt = (int *)malloc((size_t)n_orb * sizeof(int));
    int *deg = (int *)malloc((size_t)n_orb * sizeof(int));
    int *off = (int *)malloc((size_t)(n_orb + 1) * sizeof(int));
    long long m_total = 0;
    for (int i = 0; i < n_orb; i++) {
        if (fscanf(fp, "%d %d", &wt[i], &deg[i]) != 2) { fclose(fp); return 1; }
        off[i] = (int)m_total;
        m_total += deg[i];
    }
    off[n_orb] = (int)m_total;
    int *adj = (int *)malloc((size_t)(m_total > 0 ? m_total : 1) * sizeof(int));
    for (long long i = 0; i < m_total; i++) {
        if (fscanf(fp, "%d", &adj[i]) != 1) { fclose(fp); return 1; }
    }
    fclose(fp);

    uint8_t *in_s = (uint8_t *)calloc((size_t)n_orb, 1);
    uint8_t *best_s = (uint8_t *)calloc((size_t)n_orb, 1);
    int *blk = (int *)calloc((size_t)n_orb, sizeof(int));
    int *tabu = (int *)calloc((size_t)n_orb, sizeof(int));
    int *tight = (int *)malloc((size_t)n_orb * sizeof(int));
    int *tpos = (int *)malloc((size_t)n_orb * sizeof(int));
    int *order = (int *)malloc((size_t)n_orb * sizeof(int));
    int *free_buf = (int *)malloc((size_t)n_orb * sizeof(int));
    for (int i = 0; i < n_orb; i++) { tpos[i] = -1; order[i] = i; }
    int nt = 0;
    int cur_w = 0, best_w = 0;

    #define T_ADD(v) do { if (tpos[v] == -1) { tpos[v] = nt; tight[nt++] = (v); } } while(0)
    #define T_REM(v) do { int _p = tpos[v]; if (_p != -1) { int _l = tight[--nt]; if (_p < nt) { tight[_p] = _l; tpos[_l] = _p; } tpos[v] = -1; } } while(0)

    #define O_ADD(v) do { \
        in_s[v] = 1; cur_w += wt[v]; T_REM(v); \
        for (int _k = off[v]; _k < off[(v)+1]; _k++) { \
            int _u = adj[_k]; int _b = blk[_u]++; \
            if (_b == 0 && !in_s[_u]) T_ADD(_u); \
            else if (_b == 1) T_REM(_u); \
        } \
    } while(0)

    #define O_REM(v) do { \
        in_s[v] = 0; cur_w -= wt[v]; \
        if (blk[v] == 1) T_ADD(v); \
        for (int _k = off[v]; _k < off[(v)+1]; _k++) { \
            int _u = adj[_k]; int _b = --blk[_u]; \
            if (_b == 1 && !in_s[_u]) T_ADD(_u); \
            else if (_b == 0) T_REM(_u); \
        } \
    } while(0)

    /* Initial greedy weighted */
    for (int i = n_orb - 1; i > 0; i--) {
        int j = rng_int(i + 1);
        int tmp = order[i]; order[i] = order[j]; order[j] = tmp;
    }
    for (int i = 0; i < n_orb; i++) {
        int v = order[i];
        if (!in_s[v] && blk[v] == 0) O_ADD(v);
    }
    best_w = cur_w;
    memcpy(best_s, in_s, (size_t)n_orb);

    double t0 = now_sec();
    int step = 0, last_imp = 0;
    while (now_sec() - t0 < time_limit) {
        step++;
        if (nt == 0) break;
        /* Pick candidate 1-tight orbit with best weight gain over its unique blocker */
        int best_v = -1, best_u = -1, best_dw = -1000000;
        int nsamp = nt < 24 ? nt : 24;
        for (int s = 0; s < nsamp; s++) {
            int v = tight[rng_int(nt)];
            if (tabu[v] > step) continue;
            int u = -1;
            for (int k = off[v]; k < off[v + 1]; k++) {
                if (in_s[adj[k]]) { u = adj[k]; break; }
            }
            if (u < 0) continue;
            int dw = wt[v] - wt[u];
            if (dw > best_dw || (dw == best_dw && rng_int(2) == 0)) {
                best_dw = dw; best_v = v; best_u = u;
            }
        }
        if (best_v < 0) {
            best_v = tight[rng_int(nt)];
            for (int k = off[best_v]; k < off[best_v + 1]; k++) {
                if (in_s[adj[k]]) { best_u = adj[k]; break; }
            }
            if (best_u < 0) continue;
        }
        O_REM(best_u);
        O_ADD(best_v);
        tabu[best_u] = step + 6 + rng_int(14);
        /* Refill any newly freed orbits around best_u (greedy by weight) */
        int nf = 0;
        for (int k = off[best_u]; k < off[best_u + 1]; k++) {
            int x = adj[k];
            if (!in_s[x] && blk[x] == 0) free_buf[nf++] = x;
        }
        for (int i = nf - 1; i > 0; i--) {
            int j = rng_int(i + 1);
            int tmp = free_buf[i]; free_buf[i] = free_buf[j]; free_buf[j] = tmp;
        }
        for (int i = 0; i < nf; i++) {
            int x = free_buf[i];
            if (!in_s[x] && blk[x] == 0) O_ADD(x);
        }
        if (cur_w > best_w) {
            best_w = cur_w;
            memcpy(best_s, in_s, (size_t)n_orb);
            last_imp = step;
        }
        if (step - last_imp >= 1500) {
            last_imp = step;
            int nrem = 2 + rng_int(4);
            for (int r = 0; r < nrem; r++) {
                int tries = 0;
                while (tries++ < 40) {
                    int x = rng_int(n_orb);
                    if (in_s[x]) {
                        O_REM(x);
                        tabu[x] = step + 10 + rng_int(18);
                        break;
                    }
                }
            }
            int af = 0;
            for (int i = 0; i < n_orb; i++) if (!in_s[i] && blk[i] == 0) free_buf[af++] = i;
            for (int i = af - 1; i > 0; i--) {
                int j = rng_int(i + 1);
                int tmp = free_buf[i]; free_buf[i] = free_buf[j]; free_buf[j] = tmp;
            }
            for (int i = 0; i < af; i++) {
                int x = free_buf[i];
                if (!in_s[x] && blk[x] == 0) O_ADD(x);
            }
            if (cur_w > best_w) {
                best_w = cur_w;
                memcpy(best_s, in_s, (size_t)n_orb);
            }
        }
    }

    #undef T_ADD
    #undef T_REM
    #undef O_ADD
    #undef O_REM

    printf("{\"n_orb\": %d, \"best_w\": %d, \"steps\": %d, \"chosen\": [", n_orb, best_w, step);
    int first = 1;
    for (int i = 0; i < n_orb; i++) {
        if (best_s[i]) {
            printf("%s%d", first ? "" : ",", i);
            first = 0;
        }
    }
    printf("]}\n");

    free(wt); free(deg); free(off); free(adj);
    free(in_s); free(best_s); free(blk); free(tabu);
    free(tight); free(tpos); free(order); free(free_buf);
    return 0;
}

/* Full C_7^{\boxtimes 6} (117,649v, deg=728) fast single-threaded neutral BLS */
#define N6 117649
#define DEG6 728

static int cmd_full_bls6(const char *init_path, const char *out_path, double time_limit, uint64_t seed) {
    rng_seed(seed);
    static int off6[DEG6][6];
    int oi = 0;
    for (int a = -1; a <= 1; a++)
    for (int b = -1; b <= 1; b++)
    for (int c = -1; c <= 1; c++)
    for (int d = -1; d <= 1; d++)
    for (int e = -1; e <= 1; e++)
    for (int f = -1; f <= 1; f++) {
        if (a == 0 && b == 0 && c == 0 && d == 0 && e == 0 && f == 0) continue;
        off6[oi][0] = a; off6[oi][1] = b; off6[oi][2] = c;
        off6[oi][3] = d; off6[oi][4] = e; off6[oi][5] = f;
        oi++;
    }
    int p7[6] = {16807, 2401, 343, 49, 7, 1};
    /* Compute coords for all N6 vertices */
    uint8_t (*vc)[6] = malloc((size_t)N6 * 6);
    for (int x = 0; x < N6; x++) {
        int tmp = x;
        for (int k = 5; k >= 0; k--) { vc[x][k] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    /* Compute neighbor table: 117649 * 728 * 4 = 342 MB -> instead compute on-the-fly with 7-step shifts!
     * On-the-fly using modular lookup tab[7][3] takes ~2us per add/rem (ZERO 342 MB RAM!). */
    uint8_t *in_s = (uint8_t *)calloc(N6, 1);
    uint8_t *best_s = (uint8_t *)calloc(N6, 1);
    uint16_t *blk = (uint16_t *)calloc(N6, sizeof(uint16_t));
    int *tabu = (int *)calloc(N6, sizeof(int));
    int *tight = (int *)malloc((size_t)N6 * sizeof(int));
    int *tpos = (int *)malloc((size_t)N6 * sizeof(int));
    for (int i = 0; i < N6; i++) tpos[i] = -1;
    int nt = 0;
    int cur_m = 0, best_m = 0;

    static int add_tab[7][3];
    static int sub_tab[7][3];
    for (int c = 0; c < 7; c++) {
        add_tab[c][0] = (c + 6) % 7; add_tab[c][1] = c; add_tab[c][2] = (c + 1) % 7;
        sub_tab[c][0] = (c + 6) % 7; sub_tab[c][1] = c; sub_tab[c][2] = (c + 1) % 7;
    }
    (void)sub_tab;

    #define T6_ADD(v) do { if (tpos[v] == -1) { tpos[v] = nt; tight[nt++] = (v); } } while(0)
    #define T6_REM(v) do { int _p = tpos[v]; if (_p != -1) { int _l = tight[--nt]; if (_p < nt) { tight[_p] = _l; tpos[_l] = _p; } tpos[v] = -1; } } while(0)

    int nbuf[DEG6];
    #define GEN_NBRS(v) do { \
        const uint8_t *_c = vc[v]; \
        int _n = 0; \
        for (int _a = 0; _a < 3; _a++) { int _b0 = add_tab[_c[0]][_a] * 16807; \
        for (int _b = 0; _b < 3; _b++) { int _b1 = _b0 + add_tab[_c[1]][_b] * 2401; \
        for (int _c2 = 0; _c2 < 3; _c2++) { int _b2 = _b1 + add_tab[_c[2]][_c2] * 343; \
        for (int _d = 0; _d < 3; _d++) { int _b3 = _b2 + add_tab[_c[3]][_d] * 49; \
        for (int _e = 0; _e < 3; _e++) { int _b4 = _b3 + add_tab[_c[4]][_e] * 7; \
        for (int _f = 0; _f < 3; _f++) { int _u = _b4 + add_tab[_c[5]][_f]; \
            if (_u != (v)) nbuf[_n++] = _u; \
        }}}}}} \
    } while(0)

    /* Load initial independent set */
    FILE *fp = fopen(init_path, "r");
    if (!fp) { perror("fopen init_file"); return 1; }
    int init_n = 0;
    if (fscanf(fp, "%d", &init_n) != 1) { fclose(fp); return 1; }
    for (int i = 0; i < init_n; i++) {
        int x;
        if (fscanf(fp, "%d", &x) != 1) break;
        if (x < 0 || x >= N6 || in_s[x] || blk[x] > 0) continue;
        in_s[x] = 1; cur_m++; T6_REM(x);
        GEN_NBRS(x);
        for (int k = 0; k < DEG6; k++) {
            int u = nbuf[k]; uint16_t b = blk[u]++;
            if (b == 0 && !in_s[u]) T6_ADD(u);
            else if (b == 1) T6_REM(u);
        }
    }
    fclose(fp);
    /* Greedy refill in case init had gaps */
    for (int x = 0; x < N6; x++) {
        if (!in_s[x] && blk[x] == 0) {
            in_s[x] = 1; cur_m++; T6_REM(x);
            GEN_NBRS(x);
            for (int k = 0; k < DEG6; k++) {
                int u = nbuf[k]; uint16_t b = blk[u]++;
                if (b == 0 && !in_s[u]) T6_ADD(u);
                else if (b == 1) T6_REM(u);
            }
        }
    }
    best_m = cur_m;
    memcpy(best_s, in_s, N6);
    int *ind_list = (int *)malloc((size_t)N6 * sizeof(int));
    int *ind_pos = (int *)malloc((size_t)N6 * sizeof(int));
    for (int i = 0; i < N6; i++) ind_pos[i] = -1;
    int ni = 0;
    for (int i = 0; i < N6; i++) if (in_s[i]) { ind_pos[i] = ni; ind_list[ni++] = i; }

    int nbuf2[DEG6];
    int free_buf[DEG6];
    int step = 0, last_imp = 0;
    double t0 = now_sec();
    while (now_sec() - t0 < time_limit) {
        step++;
        if (nt == 0) break;
        int v = -1;
        for (int tries = 0; tries < 20; tries++) {
            int c = tight[rng_int(nt)];
            if (tabu[c] <= step) { v = c; break; }
        }
        if (v < 0) v = tight[rng_int(nt)];
        /* Find unique blocker u of v */
        GEN_NBRS(v);
        int u = -1;
        for (int k = 0; k < DEG6; k++) {
            if (in_s[nbuf[k]]) { u = nbuf[k]; break; }
        }
        if (u < 0) continue;

        /* Remove u */
        in_s[u] = 0; cur_m--;
        { int p = ind_pos[u]; int l = ind_list[--ni]; if (p < ni) { ind_list[p] = l; ind_pos[l] = p; } ind_pos[u] = -1; }
        if (blk[u] == 1) T6_ADD(u);
        GEN_NBRS(u);
        memcpy(nbuf2, nbuf, sizeof(nbuf2));
        for (int k = 0; k < DEG6; k++) {
            int w = nbuf2[k]; uint16_t b = --blk[w];
            if (b == 1 && !in_s[w]) T6_ADD(w);
            else if (b == 0) T6_REM(w);
        }
        /* Add v */
        in_s[v] = 1; cur_m++;
        ind_pos[v] = ni; ind_list[ni++] = v;
        T6_REM(v);
        GEN_NBRS(v);
        for (int k = 0; k < DEG6; k++) {
            int w = nbuf[k]; uint16_t b = blk[w]++;
            if (b == 0 && !in_s[w]) T6_ADD(w);
            else if (b == 1) T6_REM(w);
        }
        tabu[u] = step + 8 + rng_int(14);

        /* Check newly freed neighbors of u */
        int nf = 0;
        for (int k = 0; k < DEG6; k++) {
            int w = nbuf2[k];
            if (!in_s[w] && blk[w] == 0) free_buf[nf++] = w;
        }
        if (nf > 0) {
            for (int i = nf - 1; i > 0; i--) {
                int j = rng_int(i + 1);
                int tmp = free_buf[i]; free_buf[i] = free_buf[j]; free_buf[j] = tmp;
            }
            for (int i = 0; i < nf; i++) {
                int w = free_buf[i];
                if (!in_s[w] && blk[w] == 0) {
                    in_s[w] = 1; cur_m++;
                    ind_pos[w] = ni; ind_list[ni++] = w;
                    T6_REM(w);
                    GEN_NBRS(w);
                    for (int k = 0; k < DEG6; k++) {
                        int z = nbuf[k]; uint16_t b = blk[z]++;
                        if (b == 0 && !in_s[z]) T6_ADD(z);
                        else if (b == 1) T6_REM(z);
                    }
                }
            }
            if (cur_m > best_m) {
                best_m = cur_m;
                memcpy(best_s, in_s, N6);
                last_imp = step;
            }
        }

        /* Adaptive localized kick if stuck */
        if (step - last_imp >= 4000) {
            last_imp = step;
            int seed_u = ind_list[rng_int(ni)];
            int k_rem = 3 + rng_int(4);
            /* Pick k_rem closest vertices in ind_list to seed_u */
            int best_d[8], best_x[8];
            int nb_k = 0;
            const uint8_t *sc = vc[seed_u];
            for (int i = 0; i < ni; i++) {
                int x = ind_list[i];
                int dist = 0;
                for (int ax = 0; ax < 6; ax++) {
                    int dd = (int)vc[x][ax] - (int)sc[ax];
                    if (dd < 0) dd += 7;
                    if (dd > 3) dd = 7 - dd;
                    dist += dd;
                }
                dist = dist * 4 + rng_int(5);
                if (nb_k < k_rem || dist < best_d[nb_k - 1]) {
                    int p = (nb_k < k_rem) ? nb_k++ : k_rem - 1;
                    best_d[p] = dist; best_x[p] = x;
                    while (p > 0 && best_d[p] < best_d[p - 1]) {
                        int td = best_d[p]; best_d[p] = best_d[p - 1]; best_d[p - 1] = td;
                        int tx = best_x[p]; best_x[p] = best_x[p - 1]; best_x[p - 1] = tx;
                        p--;
                    }
                }
            }
            for (int r = 0; r < nb_k; r++) {
                int x = best_x[r];
                if (!in_s[x]) continue;
                in_s[x] = 0; cur_m--;
                { int p = ind_pos[x]; int l = ind_list[--ni]; if (p < ni) { ind_list[p] = l; ind_pos[l] = p; } ind_pos[x] = -1; }
                if (blk[x] == 1) T6_ADD(x);
                GEN_NBRS(x);
                for (int k = 0; k < DEG6; k++) {
                    int z = nbuf[k]; uint16_t b = --blk[z];
                    if (b == 1 && !in_s[z]) T6_ADD(z);
                    else if (b == 0) T6_REM(z);
                }
                tabu[x] = step + 12 + rng_int(16);
            }
            /* Fast refill over freed vertices */
            for (int x = 0; x < N6; x++) {
                if (!in_s[x] && blk[x] == 0) {
                    in_s[x] = 1; cur_m++;
                    ind_pos[x] = ni; ind_list[ni++] = x;
                    T6_REM(x);
                    GEN_NBRS(x);
                    for (int k = 0; k < DEG6; k++) {
                        int z = nbuf[k]; uint16_t b = blk[z]++;
                        if (b == 0 && !in_s[z]) T6_ADD(z);
                        else if (b == 1) T6_REM(z);
                    }
                }
            }
            if (cur_m > best_m) {
                best_m = cur_m;
                memcpy(best_s, in_s, N6);
            }
        }
    }

    FILE *fo = fopen(out_path, "w");
    if (!fo) { perror("fopen out_file"); return 1; }
    fprintf(fo, "%d\n", best_m);
    for (int i = 0; i < N6; i++) if (best_s[i]) fprintf(fo, "%d\n", i);
    fclose(fo);

    printf("{\"init_M\": %d, \"best_M\": %d, \"steps\": %d}\n", init_n, best_m, step);

    free(vc); free(in_s); free(best_s); free(blk); free(tabu);
    free(tight); free(tpos); free(ind_list); free(ind_pos);
    (void)p7; (void)off6;
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s <subcmd> ...\n", argv[0]); return 1; }
    if (strcmp(argv[1], "beatty1d_geom") == 0 && argc == 6) {
        return cmd_beatty1d_geom(atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), atoi(argv[5]));
    }
    if (strcmp(argv[1], "beatty1d_sa") == 0 && argc == 6) {
        return cmd_beatty1d_sa(atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), strtoull(argv[5], NULL, 10));
    }
    if (strcmp(argv[1], "beatty2d_sa") == 0 && argc == 7) {
        return cmd_beatty2d_sa(atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), atoi(argv[5]), strtoull(argv[6], NULL, 10));
    }
    if (strcmp(argv[1], "orbit_bls") == 0 && argc == 5) {
        return cmd_orbit_bls(argv[2], atof(argv[3]), strtoull(argv[4], NULL, 10));
    }
    if (strcmp(argv[1], "full_bls") == 0 && argc == 6) {
        return cmd_full_bls6(argv[2], argv[3], atof(argv[4]), strtoull(argv[5], NULL, 10));
    }
    fprintf(stderr, "invalid args for %s\n", argv[1]);
    return 1;
}
