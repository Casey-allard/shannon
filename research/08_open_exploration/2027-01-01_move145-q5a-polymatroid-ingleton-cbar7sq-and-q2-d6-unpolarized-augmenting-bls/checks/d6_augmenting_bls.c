/*
 * Move 145 Track 2 — Single-threaded C99 1-2/2-3 Augmenting BLS for C_7^{\boxtimes d} (d=4, 6).
 *
 * Upgrades over Move 144 full_bls:
 *   1. Instant 1-2 lookahead: samples up to 16 non-tabu 1-tight candidates v; takes
 *      immediately any swap (u -> v) that frees >= 1 non-adjacent neighbor of u.
 *   2. Periodic exact 2-3 augmenting search on m == 2 bridge vertices (every 400 steps):
 *      finds pairs (u1, u2) in S whose removal frees a size >= 3 independent set!
 *   3. m == 1 fault-line-targeted adaptive kicks (50% fault-line, 50% random codeword).
 *
 * Compile single-threaded:
 *   clang -O3 -std=c99 -Wall -Wextra -Werror d6_augmenting_bls.c -lm -o scratch/d6_aug_bls
 * Delete binary from scratch/ before committing!
 *
 * Usage:
 *   d6_aug_bls <d> <init_file_or_RANDOM> <out_file> <time_limit_sec> <seed>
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

static int add_tab[7][3];
static int p7[6];
static uint8_t (*vc)[6];
static uint8_t *in_s;
static uint8_t *best_s;
static uint16_t *blk;
static int *tabu;
static int *tight;
static int *tpos;
static int *m2list;
static int *m2pos;
static int *ind_list;
static int *ind_pos;
static int nt = 0, nm2 = 0, ni = 0, cur_m = 0, best_m = 0;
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
static inline void m2_add(int v) {
    if (m2pos[v] == -1) { m2pos[v] = nm2; m2list[nm2++] = v; }
}
static inline void m2_rem(int v) {
    int p = m2pos[v];
    if (p != -1) {
        int l = m2list[--nm2];
        if (p < nm2) { m2list[p] = l; m2pos[l] = p; }
        m2pos[v] = -1;
    }
}

static void gen_nbrs(int v, int *buf) {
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

static void add_vertex(int v, int *nbuf) {
    in_s[v] = 1;
    cur_m++;
    ind_pos[v] = ni; ind_list[ni++] = v;
    t_rem(v); m2_rem(v);
    gen_nbrs(v, nbuf);
    for (int k = 0; k < g_deg; k++) {
        int w = nbuf[k];
        uint16_t b = blk[w]++;
        if (b == 0 && !in_s[w]) t_add(w);
        else if (b == 1) { t_rem(w); if (!in_s[w]) m2_add(w); }
        else if (b == 2) m2_rem(w);
    }
}

static void rem_vertex(int u, int *nbuf) {
    in_s[u] = 0;
    cur_m--;
    {
        int p = ind_pos[u];
        int l = ind_list[--ni];
        if (p < ni) { ind_list[p] = l; ind_pos[l] = p; }
        ind_pos[u] = -1;
    }
    if (blk[u] == 1) t_add(u);
    else if (blk[u] == 2) m2_add(u);
    gen_nbrs(u, nbuf);
    for (int k = 0; k < g_deg; k++) {
        int w = nbuf[k];
        uint16_t b = --blk[w];
        if (b == 1 && !in_s[w]) { m2_rem(w); t_add(w); }
        else if (b == 2 && !in_s[w]) m2_add(w);
        else if (b == 0) t_rem(w);
    }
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

static void greedy_refill(int *nbuf) {
    /* Scan in randomized-offset stride coprime to g_n = 7^d (fast full scan!) */
    int stride = (g_d == 6) ? 1681 : 123; /* gcd(1681, 7) = 1, gcd(123, 7) = 1 */
    int start = rng_int(g_n);
    int x = start;
    for (int i = 0; i < g_n; i++) {
        if (!in_s[x] && blk[x] == 0) add_vertex(x, nbuf);
        x += stride;
        if (x >= g_n) x -= g_n;
    }
}

/* Try finding a 2 -> >= 3 augmenting move centered at an m == 2 bridge vertex. */
static int try_2_3_augment(int *nb1, int *nb2, int *stamp, int *gen_p, int step) {
    if (nm2 == 0) return 0;
    int cand_z[64];
    int n_samp = nm2 < 64 ? nm2 : 64;
    for (int s = 0; s < n_samp; s++) {
        int w = m2list[rng_int(nm2)];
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

        /* Collect vertices freed by removing BOTH u1 and u2:
         *   - blk[z] == 1 in N(u1) U N(u2)
         *   - blk[z] == 2 in N(u1) ∩ N(u2) (includes w!) */
        int g = ++(*gen_p);
        gen_nbrs(u1, nb1);
        gen_nbrs(u2, nb2);
        int nc = 0;
        for (int k = 0; k < g_deg; k++) {
            int z = nb1[k];
            if (in_s[z]) continue;
            if (blk[z] == 1) {
                if (nc < 64) cand_z[nc++] = z;
            } else if (blk[z] == 2) {
                stamp[z] = g;
            }
        }
        for (int k = 0; k < g_deg; k++) {
            int z = nb2[k];
            if (in_s[z]) continue;
            if (blk[z] == 1) {
                if (nc < 64) cand_z[nc++] = z;
            } else if (blk[z] == 2 && stamp[z] == g) {
                if (nc < 64) cand_z[nc++] = z;
            }
        }
        if (nc < 3) continue;

        /* Fast exact triple check for size-3 independent set inside cand_z */
        int found_a = -1, found_b = -1, found_c = -1;
        for (int i = 0; i < nc && found_a < 0; i++) {
            for (int j = i + 1; j < nc && found_a < 0; j++) {
                if (is_adj_c7(vc[cand_z[i]], vc[cand_z[j]], g_d)) continue;
                for (int k = j + 1; k < nc; k++) {
                    if (!is_adj_c7(vc[cand_z[i]], vc[cand_z[k]], g_d) &&
                        !is_adj_c7(vc[cand_z[j]], vc[cand_z[k]], g_d)) {
                        found_a = cand_z[i];
                        found_b = cand_z[j];
                        found_c = cand_z[k];
                        break;
                    }
                }
            }
        }
        if (found_a >= 0) {
            rem_vertex(u1, nb1);
            rem_vertex(u2, nb1);
            add_vertex(found_a, nb1);
            add_vertex(found_b, nb1);
            add_vertex(found_c, nb1);
            /* Also add any additional mutually compatible freed vertices! */
            for (int i = 0; i < nc; i++) {
                int z = cand_z[i];
                if (!in_s[z] && blk[z] == 0) add_vertex(z, nb1);
            }
            tabu[u1] = step + 10 + rng_int(14);
            tabu[u2] = step + 10 + rng_int(14);
            return 1;
        }
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc != 6) {
        fprintf(stderr, "usage: %s <d> <init_or_RANDOM> <out_file> <time_limit_s> <seed>\n", argv[0]);
        return 1;
    }
    g_d = atoi(argv[1]);
    if (g_d != 4 && g_d != 6) { fprintf(stderr, "d must be 4 or 6\n"); return 1; }
    const char *init_path = argv[2];
    const char *out_path = argv[3];
    double time_limit = atof(argv[4]);
    uint64_t seed = strtoull(argv[5], NULL, 10);
    rng_seed(seed);

    g_n = (g_d == 6) ? 117649 : 2401;
    g_deg = (g_d == 6) ? 728 : 80;
    int pp = 1;
    for (int k = g_d - 1; k >= 0; k--) { p7[k] = pp; pp *= 7; }
    for (int c = 0; c < 7; c++) {
        add_tab[c][0] = (c + 6) % 7;
        add_tab[c][1] = c;
        add_tab[c][2] = (c + 1) % 7;
    }

    vc = malloc((size_t)g_n * 6);
    for (int x = 0; x < g_n; x++) {
        int tmp = x;
        for (int k = g_d - 1; k >= 0; k--) { vc[x][k] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    in_s = (uint8_t *)calloc((size_t)g_n, 1);
    best_s = (uint8_t *)calloc((size_t)g_n, 1);
    blk = (uint16_t *)calloc((size_t)g_n, sizeof(uint16_t));
    tabu = (int *)calloc((size_t)g_n, sizeof(int));
    tight = (int *)malloc((size_t)g_n * sizeof(int));
    tpos = (int *)malloc((size_t)g_n * sizeof(int));
    m2list = (int *)malloc((size_t)g_n * sizeof(int));
    m2pos = (int *)malloc((size_t)g_n * sizeof(int));
    ind_list = (int *)malloc((size_t)g_n * sizeof(int));
    ind_pos = (int *)malloc((size_t)g_n * sizeof(int));
    int *stamp = (int *)calloc((size_t)g_n, sizeof(int));
    int stamp_gen = 1;
    for (int i = 0; i < g_n; i++) { tpos[i] = -1; m2pos[i] = -1; ind_pos[i] = -1; }

    int nbuf[728], nbuf2[728], free_buf[728];
    int init_m = 0;
    if (strcmp(init_path, "RANDOM") == 0) {
        int *order = (int *)malloc((size_t)g_n * sizeof(int));
        for (int i = 0; i < g_n; i++) order[i] = i;
        for (int i = g_n - 1; i > 0; i--) {
            int j = rng_int(i + 1);
            int tmp = order[i]; order[i] = order[j]; order[j] = tmp;
        }
        for (int i = 0; i < g_n; i++) {
            int v = order[i];
            if (!in_s[v] && blk[v] == 0) add_vertex(v, nbuf);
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
            if (x >= 0 && x < g_n && !in_s[x] && blk[x] == 0) add_vertex(x, nbuf);
        }
        fclose(fp);
        init_m = cur_m;
        greedy_refill(nbuf);
    }

    best_m = cur_m;
    memcpy(best_s, in_s, (size_t)g_n);

    double t0 = now_sec();
    int step = 0, last_imp = 0;
    int imp_12 = 0, imp_23 = 0, kicks = 0;
    int best_span = compute_max_span(best_s);

    while (now_sec() - t0 < time_limit) {
        step++;
        if (nt == 0) break;

        /* Periodic exact 2-3 augmenting search on m == 2 bridges */
        if ((step % 400) == 0) {
            int prev_m = cur_m;
            if (try_2_3_augment(nbuf, nbuf2, stamp, &stamp_gen, step)) {
                if (cur_m > prev_m) imp_23 += (cur_m - prev_m);
                if (cur_m > best_m) {
                    best_m = cur_m;
                    memcpy(best_s, in_s, (size_t)g_n);
                    best_span = compute_max_span(best_s);
                    last_imp = step;
                }
                continue;
            }
        }

        /* Instant 1-2 lookahead selection across up to 16 non-tabu 1-tight vertices */
        int nsamp = nt < 16 ? nt : 16;
        int chosen_v = -1, chosen_u = -1;
        int best_fc = -1;
        int tries_done = 0;
        for (int s = 0; s < nsamp; s++) {
            int v = tight[rng_int(nt)];
            if (tabu[v] > step && tries_done > 0) continue;
            tries_done++;
            gen_nbrs(v, nbuf);
            int u = -1;
            for (int k = 0; k < g_deg; k++) {
                if (in_s[nbuf[k]]) { u = nbuf[k]; break; }
            }
            if (u < 0) continue;
            /* Count how many neighbors w of u have blk[w] == 1 and w not adj to v */
            gen_nbrs(u, nbuf2);
            int fc = 0;
            for (int k = 0; k < g_deg; k++) {
                int w = nbuf2[k];
                if (w != v && !in_s[w] && blk[w] == 1 && !is_adj_c7(vc[w], vc[v], g_d)) {
                    fc++;
                    if (fc >= 2) break;
                }
            }
            if (fc > best_fc || (fc == best_fc && rng_int(tries_done) == 0)) {
                best_fc = fc;
                chosen_v = v;
                chosen_u = u;
                if (fc >= 1) break; /* Take 1-2 improving move immediately! */
            }
        }
        if (chosen_v < 0 || chosen_u < 0) continue;

        /* Execute swap u -> v */
        int prev_m = cur_m;
        rem_vertex(chosen_u, nbuf);
        add_vertex(chosen_v, nbuf2);
        tabu[chosen_u] = step + 8 + rng_int(14);

        /* Greedy refill of newly freed neighbors of chosen_u */
        gen_nbrs(chosen_u, nbuf);
        int nf = 0;
        for (int k = 0; k < g_deg; k++) {
            int w = nbuf[k];
            if (!in_s[w] && blk[w] == 0) free_buf[nf++] = w;
        }
        if (nf > 0) {
            for (int i = nf - 1; i > 0; i--) {
                int j = rng_int(i + 1);
                int tmp = free_buf[i]; free_buf[i] = free_buf[j]; free_buf[j] = tmp;
            }
            for (int i = 0; i < nf; i++) {
                int w = free_buf[i];
                if (!in_s[w] && blk[w] == 0) add_vertex(w, nbuf2);
            }
            if (cur_m > prev_m) imp_12 += (cur_m - prev_m);
            if (cur_m > best_m) {
                best_m = cur_m;
                memcpy(best_s, in_s, (size_t)g_n);
                best_span = compute_max_span(best_s);
                last_imp = step;
            }
        }

        /* Fault-line / random localized kick when stuck */
        int stag_lim = (g_d == 6) ? 3000 : 1200;
        if (step - last_imp >= stag_lim) {
            last_imp = step;
            kicks++;
            int center_v;
            if (nt > 0 && rng_int(2) == 0) center_v = tight[rng_int(nt)];
            else center_v = ind_list[rng_int(ni)];
            int k_rem = (g_d == 6) ? (4 + rng_int(5)) : (3 + rng_int(3));
            int best_d[10], best_x[10];
            int nb_k = 0;
            const uint8_t *sc = vc[center_v];
            for (int i = 0; i < ni; i++) {
                int x = ind_list[i];
                int dist = 0;
                for (int ax = 0; ax < g_d; ax++) {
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
                if (in_s[x]) {
                    rem_vertex(x, nbuf);
                    tabu[x] = step + 12 + rng_int(16);
                }
            }
            greedy_refill(nbuf);
            if (cur_m > best_m) {
                best_m = cur_m;
                memcpy(best_s, in_s, (size_t)g_n);
                best_span = compute_max_span(best_s);
            }
        }
    }

    FILE *fo = fopen(out_path, "w");
    if (!fo) { perror("fopen out_file"); return 1; }
    fprintf(fo, "%d\n", best_m);
    for (int i = 0; i < g_n; i++) if (best_s[i]) fprintf(fo, "%d\n", i);
    fclose(fo);

    printf("{\"d\": %d, \"init_M\": %d, \"best_M\": %d, \"steps\": %d, \"imp_12\": %d, \"imp_23\": %d, \"kicks\": %d, \"max_span\": %d}\n",
           g_d, init_m, best_m, step, imp_12, imp_23, kicks, best_span);

    free(vc); free(in_s); free(best_s); free(blk); free(tabu);
    free(tight); free(tpos); free(m2list); free(m2pos);
    free(ind_list); free(ind_pos); free(stamp);
    return 0;
}
