/*
 * Move 149 Track 2 — Upgraded Single-Threaded C99 Engine for Q2 (d = 6).
 *
 * Upgrades over Move 148's d6_burst_bls.c:
 *   1. refill_mode (rm):
 *      - 0: legacy Move 148 greedy_refill_fast (exact A/B control)
 *      - 1: tabu-respecting two-pass strided refill (non-tabu first, then any)
 *   2. True non-greedy dislocation burst (init_burst_k up to 64):
 *      - Records initial orig_s[], removes k_rem nearest codewords, collects ALL
 *        freed vertices, inserts Fisher-Yates shuffled NEW (!orig_s) FIRST,
 *        then shuffled OLD (orig_s) to guarantee genuine dislocation.
 *      - Reports post_burst_M, post_burst_nt, post_burst_hamming.
 *      - In nt == 0 escape kick, marks just-removed vertices tabu for 20 steps
 *        and refills with tabu-respecting two-pass refill (when rm == 1).
 *   3. Expanded kick_mode (km):
 *      - 0: small single-center (4..10, stag_lim=4000)
 *      - 1: Move 148 baseline largekick (12..22, stag_lim=6000)
 *      - 2: alternating small / 12..22
 *      - 3: wide single-center largekick (12..28, stag_lim=6000)
 *      - 4: simultaneous 2x random-center kick (L1(c1,c2) >= 6, 8..14 each, stag_lim=7000)
 *      - 5: alternating km=3 (12..28 single) and km=4 (2x 8..14, stag_lim=6500)
 *
 * Strictly single-threaded (no OpenMP, no pthreads). Compile:
 *   clang -O3 -std=c99 -Wall -Wextra -Werror d6_v2_bls.c -lm -o scratch/d6_v2_bls
 * Delete binary from scratch/ before committing!
 *
 * Subcommands:
 *   beatty2d_sa <d> <N1> <N2> <iters> <seed>
 *   fast_bls    <d> <init_or_RANDOM> <out_file> <time_limit_s> <seed> [kick_mode] [init_burst_k] [refill_mode]
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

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

static inline int is_adj_c7(const uint8_t *a, const uint8_t *b, int d) {
    int same = 1;
    for (int j = 0; j < d; j++) {
        int df = (int)a[j] - (int)b[j];
        if (df < 0) df += 7;
        if (df != 0) same = 0;
        if (df >= 2 && df <= 5) return 0;
    }
    return !same;
}

static inline int l1_torus(const uint8_t *a, const uint8_t *b, int d) {
    int dist = 0;
    for (int ax = 0; ax < d; ax++) {
        int dd = (int)a[ax] - (int)b[ax];
        if (dd < 0) dd += 7;
        if (dd > 3) dd = 7 - dd;
        dist += dd;
    }
    return dist;
}

static int p7_pow(int d) {
    int r = 1;
    for (int i = 0; i < d; i++) r *= 7;
    return r;
}

/* ==================== Subcommand 1: beatty2d_sa ==================== */
static double proxy_2d(int d, int N1, int N2, const int *a, const int *b) {
    double proxy = 0.0;
    double inv1 = 1.0 / (double)N1, inv2 = 1.0 / (double)N2;
    for (int s1 = 0; s1 < N1; s1++) {
        for (int s2 = 0; s2 < N2; s2++) {
            if (s1 == 0 && s2 == 0) continue;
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
                    if (vid[t] != vid[u] && is_adj_c7(coords + t * d, coords + u * d, d))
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
        if (ca[j] == 0 && cb[j] == 0) ca[j] = 1;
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

/* ==================== Subcommand 2: fast_bls ==================== */
static int add_tab[7][3];
static uint8_t (*vc)[6];
static uint8_t *in_s, *best_s, *orig_s;
static uint16_t *blk;
static int *tabu, *tight, *tpos, *ind_list, *ind_pos;
static int nt = 0, ni = 0, cur_m = 0, best_m = 0;
static int g_d = 6, g_n = 117649, g_deg = 728;

static inline void t_add(int v) {
    if (tpos[v] == -1) { tpos[v] = nt; tight[nt++] = v; }
}
static inline void t_rem(int v) {
    int p = tpos[v];
    if (p != -1) {
        int l = tight[--nt];
        if (p < nt) { tight[p] = l; tpos[l] = p; }
        tpos[v] = -1;
    }
}

static inline void gen_nbrs(int v, int *buf) {
    const uint8_t *c = vc[v];
    int n = 0;
    if (g_d == 6) {
        for (int a = 0; a < 3; a++) { int b0 = add_tab[c[0]][a] * 16807;
        for (int b = 0; b < 3; b++) { int b1 = b0 + add_tab[c[1]][b] * 2401;
        for (int c2 = 0; c2 < 3; c2++) { int b2 = b1 + add_tab[c[2]][c2] * 343;
        for (int d = 0; d < 3; d++) { int b3 = b2 + add_tab[c[3]][d] * 49;
        for (int e = 0; e < 3; e++) { int b4 = b3 + add_tab[c[4]][e] * 7;
        for (int f = 0; f < 3; f++) { int u = b4 + add_tab[c[5]][f];
            if (u != v) buf[n++] = u;
        }}}}}}
    } else {
        for (int a = 0; a < 3; a++) { int b0 = add_tab[c[0]][a] * 343;
        for (int b = 0; b < 3; b++) { int b1 = b0 + add_tab[c[1]][b] * 49;
        for (int c2 = 0; c2 < 3; c2++) { int b2 = b1 + add_tab[c[2]][c2] * 7;
        for (int d = 0; d < 3; d++) { int u = b2 + add_tab[c[3]][d];
            if (u != v) buf[n++] = u;
        }}}}
    }
}

static inline void add_v(int v, int *nbuf) {
    in_s[v] = 1; cur_m++;
    ind_pos[v] = ni; ind_list[ni++] = v;
    t_rem(v);
    gen_nbrs(v, nbuf);
    for (int k = 0; k < g_deg; k++) {
        int w = nbuf[k]; uint16_t b = blk[w]++;
        if (b == 0 && !in_s[w]) t_add(w);
        else if (b == 1) t_rem(w);
    }
}

static inline void rem_v(int u, int *nbuf) {
    in_s[u] = 0; cur_m--;
    {
        int p = ind_pos[u];
        int l = ind_list[--ni];
        if (p < ni) { ind_list[p] = l; ind_pos[l] = p; }
        ind_pos[u] = -1;
    }
    if (blk[u] == 1) t_add(u);
    gen_nbrs(u, nbuf);
    for (int k = 0; k < g_deg; k++) {
        int w = nbuf[k]; uint16_t b = --blk[w];
        if (b == 1 && !in_s[w]) t_add(w);
        else if (b == 0) t_rem(w);
    }
}

static void greedy_refill_fast(int *nbuf) {
    int stride = (g_d == 6) ? 1681 : 123;
    int x = rng_int(g_n);
    for (int i = 0; i < g_n; i++) {
        if (!in_s[x] && blk[x] == 0) add_v(x, nbuf);
        x += stride;
        if (x >= g_n) x -= g_n;
    }
}

static void refill_tabu_twopass(int *nbuf, int step) {
    int stride = (g_d == 6) ? 1681 : 123;
    int x = rng_int(g_n);
    for (int i = 0; i < g_n; i++) {
        if (!in_s[x] && blk[x] == 0 && tabu[x] <= step) add_v(x, nbuf);
        x += stride;
        if (x >= g_n) x -= g_n;
    }
    x = rng_int(g_n);
    for (int i = 0; i < g_n; i++) {
        if (!in_s[x] && blk[x] == 0) add_v(x, nbuf);
        x += stride;
        if (x >= g_n) x -= g_n;
    }
}

static int pick_k_nearest(int seed_u, int k_rem, int *best_x, int max_k, int exclude_flag, const uint8_t *excl) {
    int best_d[64];
    if (k_rem > max_k) k_rem = max_k;
    if (k_rem > 64) k_rem = 64;
    int nb_k = 0;
    const uint8_t *sc = vc[seed_u];
    for (int i = 0; i < ni; i++) {
        int x = ind_list[i];
        if (exclude_flag && excl[x]) continue;
        int dist = l1_torus(vc[x], sc, g_d) * 4 + rng_int(5);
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
    return nb_k;
}

static void shuffle_ints(int *arr, int n) {
    for (int i = n - 1; i > 0; i--) {
        int j = rng_int(i + 1);
        int tmp = arr[i]; arr[i] = arr[j]; arr[j] = tmp;
    }
}

/* Lightweight 2 -> >=3 augmenting search (only called when cur_m < 1020!) */
static int try_2_3_low(int *nb1, int *nb2, int *stamp, int *gen_p, int step) {
    int cand_z[64];
    for (int tries = 0; tries < 24; tries++) {
        int u_seed = ind_list[rng_int(ni)];
        gen_nbrs(u_seed, nb1);
        int w = -1;
        for (int s = 0; s < 30; s++) {
            int z = nb1[rng_int(g_deg)];
            if (!in_s[z] && blk[z] == 2) { w = z; break; }
        }
        if (w < 0) continue;
        gen_nbrs(w, nb1);
        int u1 = -1, u2 = -1;
        for (int k = 0; k < g_deg; k++) {
            int z = nb1[k];
            if (in_s[z]) {
                if (u1 < 0) u1 = z;
                else { u2 = z; break; }
            }
        }
        if (u1 < 0 || u2 < 0) continue;
        if (tabu[u1] > step && tabu[u2] > step) continue;

        int g = ++(*gen_p);
        gen_nbrs(u1, nb1);
        gen_nbrs(u2, nb2);
        int nc = 0;
        for (int k = 0; k < g_deg; k++) {
            int z = nb1[k];
            if (in_s[z]) continue;
            if (blk[z] == 1) { if (nc < 64) cand_z[nc++] = z; }
            else if (blk[z] == 2) stamp[z] = g;
        }
        for (int k = 0; k < g_deg; k++) {
            int z = nb2[k];
            if (in_s[z]) continue;
            if (blk[z] == 1) { if (nc < 64) cand_z[nc++] = z; }
            else if (blk[z] == 2 && stamp[z] == g) { if (nc < 64) cand_z[nc++] = z; }
        }
        if (nc < 3) continue;
        int fa = -1, fb = -1, fc = -1;
        for (int i = 0; i < nc && fa < 0; i++) {
            for (int j = i + 1; j < nc && fa < 0; j++) {
                if (is_adj_c7(vc[cand_z[i]], vc[cand_z[j]], g_d)) continue;
                for (int k = j + 1; k < nc; k++) {
                    if (!is_adj_c7(vc[cand_z[i]], vc[cand_z[k]], g_d) &&
                        !is_adj_c7(vc[cand_z[j]], vc[cand_z[k]], g_d)) {
                        fa = cand_z[i]; fb = cand_z[j]; fc = cand_z[k];
                        break;
                    }
                }
            }
        }
        if (fa >= 0) {
            rem_v(u1, nb1); rem_v(u2, nb1);
            add_v(fa, nb1); add_v(fb, nb1); add_v(fc, nb1);
            for (int i = 0; i < nc; i++) {
                int z = cand_z[i];
                if (!in_s[z] && blk[z] == 0) add_v(z, nb1);
            }
            tabu[u1] = step + 10 + rng_int(14);
            tabu[u2] = step + 10 + rng_int(14);
            return 1;
        }
    }
    return 0;
}

static int compute_max_span(const uint8_t *s_mask) {
    int cnt[6][7];
    memset(cnt, 0, sizeof(cnt));
    for (int i = 0; i < g_n; i++) {
        if (s_mask[i]) {
            for (int ax = 0; ax < g_d; ax++) cnt[ax][vc[i][ax]]++;
        }
    }
    int ms = 0;
    for (int ax = 0; ax < g_d; ax++) {
        int mn = 1000000, mx = 0;
        for (int c = 0; c < 7; c++) {
            if (cnt[ax][c] < mn) mn = cnt[ax][c];
            if (cnt[ax][c] > mx) mx = cnt[ax][c];
        }
        if (mx - mn > ms) ms = mx - mn;
    }
    return ms;
}

static int cmd_fast_bls(int d, const char *init_path, const char *out_path, double time_limit, uint64_t seed, int kick_mode, int init_burst_k, int refill_mode) {
    rng_seed(seed);
    g_d = d;
    g_n = (d == 6) ? 117649 : 2401;
    g_deg = (d == 6) ? 728 : 80;
    for (int c = 0; c < 7; c++) {
        add_tab[c][0] = (c + 6) % 7;
        add_tab[c][1] = c;
        add_tab[c][2] = (c + 1) % 7;
    }

    vc = malloc((size_t)g_n * 6);
    for (int x = 0; x < g_n; x++) {
        int tmp = x;
        for (int k = d - 1; k >= 0; k--) { vc[x][k] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    in_s = (uint8_t *)calloc((size_t)g_n, 1);
    best_s = (uint8_t *)calloc((size_t)g_n, 1);
    orig_s = (uint8_t *)calloc((size_t)g_n, 1);
    blk = (uint16_t *)calloc((size_t)g_n, sizeof(uint16_t));
    tabu = (int *)calloc((size_t)g_n, sizeof(int));
    tight = (int *)malloc((size_t)g_n * sizeof(int));
    tpos = (int *)malloc((size_t)g_n * sizeof(int));
    ind_list = (int *)malloc((size_t)g_n * sizeof(int));
    ind_pos = (int *)malloc((size_t)g_n * sizeof(int));
    int *stamp = (int *)calloc((size_t)g_n, sizeof(int));
    int stamp_gen = 1;
    for (int i = 0; i < g_n; i++) { tpos[i] = -1; ind_pos[i] = -1; }

    int nbuf[728], nbuf2[728], free_buf[728];
    int init_m = 0;
    if (strcmp(init_path, "RANDOM") == 0) {
        int *order = (int *)malloc((size_t)g_n * sizeof(int));
        for (int i = 0; i < g_n; i++) order[i] = i;
        shuffle_ints(order, g_n);
        for (int i = 0; i < g_n; i++) {
            if (!in_s[order[i]] && blk[order[i]] == 0) add_v(order[i], nbuf);
        }
        free(order);
        init_m = cur_m;
    } else {
        FILE *fp = fopen(init_path, "r");
        if (!fp) { perror("fopen init_file"); return 1; }
        int cnt = 0;
        if (fscanf(fp, "%d", &cnt) != 1) { fclose(fp); return 1; }
        for (int i = 0; i < cnt; i++) {
            int x;
            if (fscanf(fp, "%d", &x) != 1) break;
            if (x >= 0 && x < g_n && !in_s[x] && blk[x] == 0) add_v(x, nbuf);
        }
        fclose(fp);
        init_m = cur_m;
        greedy_refill_fast(nbuf);
    }

    memcpy(orig_s, in_s, (size_t)g_n);
    best_m = cur_m;
    memcpy(best_s, in_s, (size_t)g_n);

    int post_burst_m = cur_m;
    int post_burst_nt = nt;
    int post_burst_hamming = 0;

    /* True non-greedy dislocation burst: remove k_rem nearest, insert NEW (!orig_s) FIRST! */
    if (init_burst_k > 0 && ni > 0) {
        int k_rem = init_burst_k > 64 ? 64 : init_burst_k;
        int seed_u = ind_list[rng_int(ni)];
        int best_x[64];
        int nb_k = pick_k_nearest(seed_u, k_rem, best_x, 64, 0, NULL);
        for (int r = 0; r < nb_k; r++) {
            int x = best_x[r];
            if (in_s[x]) {
                rem_v(x, nbuf);
                tabu[x] = 25;
            }
        }
        int *new_free = (int *)malloc((size_t)g_n * sizeof(int));
        int *old_free = (int *)malloc((size_t)g_n * sizeof(int));
        int nn = 0, no = 0;
        for (int x = 0; x < g_n; x++) {
            if (!in_s[x] && blk[x] == 0) {
                if (!orig_s[x]) new_free[nn++] = x;
                else old_free[no++] = x;
            }
        }
        shuffle_ints(new_free, nn);
        shuffle_ints(old_free, no);
        for (int i = 0; i < nn; i++) {
            int x = new_free[i];
            if (!in_s[x] && blk[x] == 0) add_v(x, nbuf);
        }
        for (int i = 0; i < no; i++) {
            int x = old_free[i];
            if (!in_s[x] && blk[x] == 0) add_v(x, nbuf);
        }
        free(new_free);
        free(old_free);

        post_burst_m = cur_m;
        post_burst_nt = nt;
        int ham = 0;
        for (int x = 0; x < g_n; x++) if (in_s[x] != orig_s[x]) ham++;
        post_burst_hamming = ham;
        if (cur_m > best_m) {
            best_m = cur_m;
            memcpy(best_s, in_s, (size_t)g_n);
        }
    }

    double t0 = now_sec();
    double next_log = 5.0;
    int step = 0, last_imp = 0, kicks = 0, imp_23 = 0, nt0_kicks = 0;
    int best_x1[64], best_x2[64];

    int traj_cap = 128, traj_n = 0;
    double traj_t[128];
    int traj_step[128], traj_cur[128], traj_best[128];

    while (1) {
        double elapsed = now_sec() - t0;
        if (elapsed >= time_limit) break;
        if (elapsed >= next_log && traj_n < traj_cap) {
            traj_t[traj_n] = elapsed;
            traj_step[traj_n] = step;
            traj_cur[traj_n] = cur_m;
            traj_best[traj_n] = best_m;
            traj_n++;
            next_log += 5.0;
        }
        step++;

        if (nt == 0) {
            if (ni == 0) break;
            nt0_kicks++;
            kicks++;
            int seed_u = ind_list[rng_int(ni)];
            int k_rem = (refill_mode == 1) ? (10 + rng_int(9)) : 8;
            int nb_k = pick_k_nearest(seed_u, k_rem, best_x1, 64, 0, NULL);
            for (int r = 0; r < nb_k; r++) {
                int x = best_x1[r];
                if (in_s[x]) {
                    rem_v(x, nbuf);
                    if (refill_mode == 1) tabu[x] = step + 20;
                }
            }
            if (refill_mode == 1) refill_tabu_twopass(nbuf, step);
            else greedy_refill_fast(nbuf);
            if (cur_m > best_m) {
                best_m = cur_m;
                memcpy(best_s, in_s, (size_t)g_n);
            }
            continue;
        }

        /* Gated 2-3 augmenting search ONLY when cur_m < 1020! */
        if (d == 6 && cur_m < 1020 && (step % 500) == 0) {
            int prev_m = cur_m;
            if (try_2_3_low(nbuf, nbuf2, stamp, &stamp_gen, step)) {
                if (cur_m > prev_m) imp_23 += (cur_m - prev_m);
                if (cur_m > best_m) {
                    best_m = cur_m;
                    memcpy(best_s, in_s, (size_t)g_n);
                    last_imp = step;
                }
                continue;
            }
        }

        /* Fast 1-1 neutral BLS swap */
        int v = -1;
        for (int tries = 0; tries < 20; tries++) {
            int c = tight[rng_int(nt)];
            if (tabu[c] <= step) { v = c; break; }
        }
        if (v < 0) v = tight[rng_int(nt)];
        gen_nbrs(v, nbuf);
        int u = -1;
        for (int k = 0; k < g_deg; k++) {
            if (in_s[nbuf[k]]) { u = nbuf[k]; break; }
        }
        if (u < 0) continue;

        /* Remove u (save u's neighbors in nbuf2) */
        in_s[u] = 0; cur_m--;
        {
            int p = ind_pos[u];
            int l = ind_list[--ni];
            if (p < ni) { ind_list[p] = l; ind_pos[l] = p; }
            ind_pos[u] = -1;
        }
        if (blk[u] == 1) t_add(u);
        gen_nbrs(u, nbuf2);
        for (int k = 0; k < g_deg; k++) {
            int w = nbuf2[k]; uint16_t b = --blk[w];
            if (b == 1 && !in_s[w]) t_add(w);
            else if (b == 0) t_rem(w);
        }
        add_v(v, nbuf);
        tabu[u] = step + 8 + rng_int(14);

        /* Greedy refill of newly freed neighbors of u */
        int nf = 0;
        for (int k = 0; k < g_deg; k++) {
            int w = nbuf2[k];
            if (!in_s[w] && blk[w] == 0) free_buf[nf++] = w;
        }
        if (nf > 0) {
            shuffle_ints(free_buf, nf);
            for (int i = 0; i < nf; i++) {
                int w = free_buf[i];
                if (!in_s[w] && blk[w] == 0) add_v(w, nbuf);
            }
            if (cur_m > best_m) {
                best_m = cur_m;
                memcpy(best_s, in_s, (size_t)g_n);
                last_imp = step;
            }
        }

        /* Kick schedule */
        int stag_lim;
        if (d != 6) stag_lim = 1200;
        else if (kick_mode == 0) stag_lim = 4000;
        else if (kick_mode == 4) stag_lim = 7000;
        else if (kick_mode == 5) stag_lim = 6500;
        else stag_lim = 6000;

        if (step - last_imp >= stag_lim) {
            last_imp = step;
            kicks++;
            int mode_now = kick_mode;
            if (kick_mode == 2) mode_now = (kicks % 2 == 1) ? 1 : 0;
            else if (kick_mode == 5) mode_now = (kicks % 2 == 1) ? 3 : 4;

            if (d == 6 && mode_now == 4) {
                /* Simultaneous 2x random-center kick (L1(c1,c2) >= 6, 8..14 each) */
                int c1 = ind_list[rng_int(ni)];
                int c2 = c1;
                for (int t = 0; t < 20; t++) {
                    int cand = ind_list[rng_int(ni)];
                    if (l1_torus(vc[c1], vc[cand], d) >= 6) { c2 = cand; break; }
                }
                int k1 = 8 + rng_int(7);
                int k2 = 8 + rng_int(7);
                int n1 = pick_k_nearest(c1, k1, best_x1, 64, 0, NULL);
                for (int r = 0; r < n1; r++) {
                    int x = best_x1[r];
                    if (in_s[x]) { rem_v(x, nbuf); tabu[x] = step + 14 + rng_int(18); }
                }
                if (c2 != c1 && ni > 0) {
                    int n2 = pick_k_nearest(c2, k2, best_x2, 64, 0, NULL);
                    for (int r = 0; r < n2; r++) {
                        int x = best_x2[r];
                        if (in_s[x]) { rem_v(x, nbuf); tabu[x] = step + 14 + rng_int(18); }
                    }
                }
            } else {
                int k_rem;
                if (d != 6) k_rem = 3 + rng_int(4);
                else if (mode_now == 0) k_rem = 4 + rng_int(7);
                else if (mode_now == 1) k_rem = 12 + rng_int(11);
                else k_rem = 12 + rng_int(17); /* mode_now == 3: 12..28 */
                int seed_u = ind_list[rng_int(ni)];
                int nb_k = pick_k_nearest(seed_u, k_rem, best_x1, 64, 0, NULL);
                for (int r = 0; r < nb_k; r++) {
                    int x = best_x1[r];
                    if (in_s[x]) { rem_v(x, nbuf); tabu[x] = step + 14 + rng_int(18); }
                }
            }
            if (refill_mode == 1) refill_tabu_twopass(nbuf, step);
            else greedy_refill_fast(nbuf);
            if (cur_m > best_m) {
                best_m = cur_m;
                memcpy(best_s, in_s, (size_t)g_n);
            }
        }
    }

    double tot_t = now_sec() - t0;
    if (traj_n < traj_cap) {
        traj_t[traj_n] = tot_t;
        traj_step[traj_n] = step;
        traj_cur[traj_n] = cur_m;
        traj_best[traj_n] = best_m;
        traj_n++;
    }
    int best_span = compute_max_span(best_s);

    FILE *fo = fopen(out_path, "w");
    if (!fo) { perror("fopen out_file"); return 1; }
    fprintf(fo, "%d\n", best_m);
    for (int i = 0; i < g_n; i++) if (best_s[i]) fprintf(fo, "%d\n", i);
    fclose(fo);

    printf("{\"d\": %d, \"kick_mode\": %d, \"refill_mode\": %d, \"init_burst_k\": %d, "
           "\"init_M\": %d, \"post_burst_M\": %d, \"post_burst_nt\": %d, \"post_burst_hamming\": %d, "
           "\"best_M\": %d, \"steps\": %d, \"elapsed\": %.3f, \"steps_per_sec\": %.1f, "
           "\"imp_23\": %d, \"kicks\": %d, \"nt0_kicks\": %d, \"max_span\": %d, \"trajectory\": [",
           d, kick_mode, refill_mode, init_burst_k,
           init_m, post_burst_m, post_burst_nt, post_burst_hamming,
           best_m, step, tot_t, tot_t > 0 ? step / tot_t : 0.0,
           imp_23, kicks, nt0_kicks, best_span);
    for (int i = 0; i < traj_n; i++) {
        printf("%s{\"t\": %.2f, \"step\": %d, \"cur_m\": %d, \"best_m\": %d}",
               i ? "," : "", traj_t[i], traj_step[i], traj_cur[i], traj_best[i]);
    }
    printf("]}\n");

    free(vc); free(in_s); free(best_s); free(orig_s); free(blk); free(tabu);
    free(tight); free(tpos); free(ind_list); free(ind_pos); free(stamp);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s <beatty2d_sa|fast_bls> ...\n", argv[0]); return 1; }
    if (strcmp(argv[1], "beatty2d_sa") == 0 && argc == 7) {
        return cmd_beatty2d_sa(atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), atoi(argv[5]), strtoull(argv[6], NULL, 10));
    }
    if (strcmp(argv[1], "fast_bls") == 0 && argc >= 7 && argc <= 10) {
        int km = (argc >= 8) ? atoi(argv[7]) : 0;
        int bk = (argc >= 9) ? atoi(argv[8]) : 0;
        int rm = (argc >= 10) ? atoi(argv[9]) : 1;
        return cmd_fast_bls(atoi(argv[2]), argv[3], argv[4], atof(argv[5]), strtoull(argv[6], NULL, 10), km, bk, rm);
    }
    fprintf(stderr, "invalid args for %s\n", argv[1]);
    return 1;
}
