/*
 * Move 150 Track 2 — Single-Threaded C99 Signed phi_1^{tensor d} E_I-Guided BLS Engine.
 *
 * Adds exact O(M) Lovasz root-kernel energy guidance delta_E_I(u -> v) over K
 * candidate non-tabu 1-tight swaps:
 *   phi_1 = DFT^{-1}(sqrt(1 + 2 u_1 cos(2 pi k / 7))), u_1 = 1 / (2 cos(pi/7))
 *   delta_E_I(u, v) = sum_{y in I, y != u} (phi_d(v - y) - phi_d(u - y))
 *   pg = -1: minimize E_I (seek stronger negative +-2 cancellation)
 *   pg =  0: neutral Move 149 fast 1-1 BLS
 *   pg = +1: maximize E_I (control sign flip)
 *
 * Strictly single-threaded (no OpenMP, no pthreads). Compile:
 *   clang -O3 -std=c99 -Wall -Wextra -Werror d6_psi_bls.c -lm -o scratch/d6_psi_bls
 * Delete binary from scratch/ before committing!
 *
 * CLI:
 *   psi_bls <d> <init_or_RANDOM> <out_file> <time_limit_s> <seed> <kick_mode> <refill_mode> <psi_guide> <sample_k>
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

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

static double phi1[7];
static double phi1_diff[7][7];

static void init_lovasz_phi1(void) {
    double u1 = 1.0 / (2.0 * cos(M_PI / 7.0));
    double sq_lam[7];
    for (int k = 0; k < 7; k++) {
        double lam = 1.0 + 2.0 * u1 * cos(2.0 * M_PI * (double)k / 7.0);
        if (lam < 0.0) lam = 0.0;
        sq_lam[k] = sqrt(lam);
    }
    for (int x = 0; x < 7; x++) {
        double s = 0.0;
        for (int k = 0; k < 7; k++) {
            s += sq_lam[k] * cos(2.0 * M_PI * (double)(k * x) / 7.0);
        }
        phi1[x] = s / 7.0;
    }
    for (int a = 0; a < 7; a++) {
        for (int b = 0; b < 7; b++) {
            phi1_diff[a][b] = phi1[(a - b + 7) % 7];
        }
    }
}

static int add_tab[7][3];
static uint8_t (*vc)[6];
static uint8_t *in_s, *best_s;
static uint16_t *blk;
static int *tabu, *tight, *tpos, *ind_list, *ind_pos;
static int nt = 0, ni = 0, cur_m = 0, best_m = 0;
static int g_d = 6, g_n = 117649, g_deg = 728;

static inline double phi_d_pair(const uint8_t *a, const uint8_t *b) {
    if (g_d == 6) {
        return phi1_diff[a[0]][b[0]] * phi1_diff[a[1]][b[1]] * phi1_diff[a[2]][b[2]]
             * phi1_diff[a[3]][b[3]] * phi1_diff[a[4]][b[4]] * phi1_diff[a[5]][b[5]];
    }
    return phi1_diff[a[0]][b[0]] * phi1_diff[a[1]][b[1]]
         * phi1_diff[a[2]][b[2]] * phi1_diff[a[3]][b[3]];
}

static double eval_delta_ei(int u, int v) {
    const uint8_t *cu = vc[u];
    const uint8_t *cv = vc[v];
    double s = 0.0;
    for (int i = 0; i < ni; i++) {
        int y = ind_list[i];
        if (y == u) continue;
        const uint8_t *cy = vc[y];
        s += phi_d_pair(cv, cy) - phi_d_pair(cu, cy);
    }
    return s;
}

static double compute_ei_full(const uint8_t *s_mask) {
    int *pts = (int *)malloc((size_t)g_n * sizeof(int));
    int m = 0;
    for (int i = 0; i < g_n; i++) if (s_mask[i]) pts[m++] = i;
    double p0 = pow(phi1[0], (double)g_d);
    double sum_all = 0.0;
    for (int i = 0; i < m; i++) {
        const uint8_t *ci = vc[pts[i]];
        for (int j = i + 1; j < m; j++) {
            sum_all += 2.0 * phi_d_pair(ci, vc[pts[j]]);
        }
    }
    free(pts);
    return (m > 0) ? (p0 + sum_all / (double)m) : 0.0;
}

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

static void shuffle_ints(int *arr, int n) {
    for (int i = n - 1; i > 0; i--) {
        int j = rng_int(i + 1);
        int tmp = arr[i]; arr[i] = arr[j]; arr[j] = tmp;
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

static int pick_k_nearest(int seed_u, int k_rem, int *best_x, int max_k) {
    int best_d[64];
    if (k_rem > max_k) k_rem = max_k;
    if (k_rem > 64) k_rem = 64;
    int nb_k = 0;
    const uint8_t *sc = vc[seed_u];
    for (int i = 0; i < ni; i++) {
        int x = ind_list[i];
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

static int cmd_psi_bls(int d, const char *init_path, const char *out_path, double time_limit,
                       uint64_t seed, int kick_mode, int refill_mode, int psi_guide, int sample_k) {
    rng_seed(seed);
    init_lovasz_phi1();
    g_d = d;
    g_n = (d == 6) ? 117649 : 2401;
    g_deg = (d == 6) ? 728 : 80;
    if (sample_k < 1) sample_k = 1;
    if (sample_k > 8) sample_k = 8;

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
    blk = (uint16_t *)calloc((size_t)g_n, sizeof(uint16_t));
    tabu = (int *)calloc((size_t)g_n, sizeof(int));
    tight = (int *)malloc((size_t)g_n * sizeof(int));
    tpos = (int *)malloc((size_t)g_n * sizeof(int));
    ind_list = (int *)malloc((size_t)g_n * sizeof(int));
    ind_pos = (int *)malloc((size_t)g_n * sizeof(int));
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

    best_m = cur_m;
    memcpy(best_s, in_s, (size_t)g_n);

    double t0 = now_sec();
    double next_log = 10.0;
    int step = 0, last_imp = 0, kicks = 0;
    int best_x1[64], best_x2[64];
    int traj_cap = 64, traj_n = 0;
    double traj_t[64];
    int traj_step[64], traj_cur[64], traj_best[64];

    while (1) {
        double elapsed = now_sec() - t0;
        if (elapsed >= time_limit) break;
        if (elapsed >= next_log && traj_n < traj_cap) {
            traj_t[traj_n] = elapsed;
            traj_step[traj_n] = step;
            traj_cur[traj_n] = cur_m;
            traj_best[traj_n] = best_m;
            traj_n++;
            next_log += 10.0;
        }
        step++;

        if (nt == 0) {
            if (ni == 0) break;
            kicks++;
            int seed_u = ind_list[rng_int(ni)];
            int nb_k = pick_k_nearest(seed_u, 10 + rng_int(9), best_x1, 64);
            for (int r = 0; r < nb_k; r++) {
                int x = best_x1[r];
                if (in_s[x]) { rem_v(x, nbuf); if (refill_mode == 1) tabu[x] = step + 20; }
            }
            if (refill_mode == 1) refill_tabu_twopass(nbuf, step);
            else greedy_refill_fast(nbuf);
            if (cur_m > best_m) { best_m = cur_m; memcpy(best_s, in_s, (size_t)g_n); }
            continue;
        }

        int u = -1, v = -1;
        if (psi_guide == 0) {
            for (int tries = 0; tries < 20; tries++) {
                int c = tight[rng_int(nt)];
                if (tabu[c] <= step) { v = c; break; }
            }
            if (v < 0) v = tight[rng_int(nt)];
            gen_nbrs(v, nbuf);
            for (int k = 0; k < g_deg; k++) {
                if (in_s[nbuf[k]]) { u = nbuf[k]; break; }
            }
        } else {
            double best_score = (psi_guide < 0) ? 1e30 : -1e30;
            int cv[8], nc = 0;
            for (int tries = 0; tries < 24 && nc < sample_k; tries++) {
                int c = tight[rng_int(nt)];
                if (tabu[c] > step) continue;
                int dup = 0;
                for (int j = 0; j < nc; j++) if (cv[j] == c) { dup = 1; break; }
                if (!dup) cv[nc++] = c;
            }
            if (nc == 0) cv[nc++] = tight[rng_int(nt)];
            for (int j = 0; j < nc; j++) {
                int cj = cv[j];
                gen_nbrs(cj, nbuf);
                int uj = -1;
                for (int k = 0; k < g_deg; k++) {
                    if (in_s[nbuf[k]]) { uj = nbuf[k]; break; }
                }
                if (uj < 0) continue;
                double d_ei = eval_delta_ei(uj, cj);
                if ((psi_guide < 0 && d_ei < best_score) || (psi_guide > 0 && d_ei > best_score)) {
                    best_score = d_ei;
                    u = uj;
                    v = cj;
                }
            }
        }
        if (u < 0 || v < 0) continue;

        /* Remove u */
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

        int stag_lim = (d != 6) ? 1200 : ((psi_guide != 0) ? 2500 : ((kick_mode == 4) ? 7000 : ((kick_mode == 5) ? 6500 : 6000)));
        if (step - last_imp >= stag_lim) {
            last_imp = step;
            kicks++;
            int mode_now = kick_mode;
            if (kick_mode == 5) mode_now = (kicks % 2 == 1) ? 3 : 4;
            if (d == 6 && mode_now == 4) {
                int c1 = ind_list[rng_int(ni)];
                int c2 = c1;
                for (int t = 0; t < 20; t++) {
                    int cand = ind_list[rng_int(ni)];
                    if (l1_torus(vc[c1], vc[cand], d) >= 6) { c2 = cand; break; }
                }
                int n1 = pick_k_nearest(c1, 8 + rng_int(7), best_x1, 64);
                for (int r = 0; r < n1; r++) {
                    int x = best_x1[r];
                    if (in_s[x]) { rem_v(x, nbuf); tabu[x] = step + 14 + rng_int(18); }
                }
                if (c2 != c1 && ni > 0) {
                    int n2 = pick_k_nearest(c2, 8 + rng_int(7), best_x2, 64);
                    for (int r = 0; r < n2; r++) {
                        int x = best_x2[r];
                        if (in_s[x]) { rem_v(x, nbuf); tabu[x] = step + 14 + rng_int(18); }
                    }
                }
            } else {
                int k_rem = (d != 6) ? (3 + rng_int(4)) : ((mode_now == 1) ? (12 + rng_int(11)) : (12 + rng_int(17)));
                int seed_u = ind_list[rng_int(ni)];
                int nb_k = pick_k_nearest(seed_u, k_rem, best_x1, 64);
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
    int best_span = compute_max_span(best_s);
    double best_ei = compute_ei_full(best_s);

    FILE *fo = fopen(out_path, "w");
    if (!fo) { perror("fopen out_file"); return 1; }
    fprintf(fo, "%d\n", best_m);
    for (int i = 0; i < g_n; i++) if (best_s[i]) fprintf(fo, "%d\n", i);
    fclose(fo);

    printf("{\"d\": %d, \"psi_guide\": %d, \"sample_k\": %d, \"kick_mode\": %d, \"refill_mode\": %d, "
           "\"init_M\": %d, \"best_M\": %d, \"best_E_I\": %.6f, \"steps\": %d, \"elapsed\": %.3f, "
           "\"steps_per_sec\": %.1f, \"kicks\": %d, \"max_span\": %d, \"trajectory\": [",
           d, psi_guide, sample_k, kick_mode, refill_mode,
           init_m, best_m, best_ei, step, tot_t, tot_t > 0 ? step / tot_t : 0.0, kicks, best_span);
    for (int i = 0; i < traj_n; i++) {
        printf("%s{\"t\": %.2f, \"step\": %d, \"cur_m\": %d, \"best_m\": %d}",
               i ? "," : "", traj_t[i], traj_step[i], traj_cur[i], traj_best[i]);
    }
    printf("]}\n");

    free(vc); free(in_s); free(best_s); free(blk); free(tabu);
    free(tight); free(tpos); free(ind_list); free(ind_pos);
    return 0;
}

int main(int argc, char **argv) {
    if (argc != 11 || strcmp(argv[1], "psi_bls") != 0) {
        fprintf(stderr, "usage: %s psi_bls <d> <init> <out> <tl> <seed> <km> <rm> <pg> <K>\n", argv[0]);
        return 1;
    }
    return cmd_psi_bls(
        atoi(argv[2]), argv[3], argv[4], atof(argv[5]),
        strtoull(argv[6], NULL, 10), atoi(argv[7]), atoi(argv[8]), atoi(argv[9]), atoi(argv[10])
    );
}
