/* Move 143 Track 2 (Part 2B) — Single-Threaded C99 Lovasz-Homotopy
 * Unpolarized Global Search on C_7^{\boxtimes 6} (N = 117,649).
 *
 * Maintains exact integer conflict count deg[v] and exact Lovasz neighbor
 * field field[v] = sum_{u in S \cap N(v)} u1^{wt(u-v)} with O(1) swap delta
 * evaluation and O(728) incremental neighbor updates.
 *
 * Homotopy objective at fixed cardinality M:
 *   E_{beta, gamma}(S) = 0.5 * sum_{x!=y in S, x~y} (u1^{wt(x-y)} + beta)
 *                      + gamma * sum_{a=0..5} sum_{r=0..6} (cnt[a][r] - M/7)^2
 *
 * After annealing beta: 0 -> 0.5 -> 2 -> 10 -> 40, extracts a strict 0-edge IS
 * via minimum-conflict greedy pruning + maximal augmentation + 1-1/1-2 plateau
 * breakout (still single-threaded, zero matmul, zero external deps).
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define D 6
#define P 7
#define N 117649
#define DEG 728 /* 3^6 - 1 */

static const int P7[D] = {16807, 2401, 343, 49, 7, 1};
static int nb_off[DEG][D];
static double nb_wt[DEG];
static uint8_t coords[N][D];

/* xoshiro256** PRNG */
static uint64_t rng_s[4];
static uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t rng_next(void) {
    const uint64_t res = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1]; rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return res;
}
static void rng_seed(uint64_t s) {
    for (int i = 0; i < 4; i++) {
        s += 0x9e3779b97f4a7c15ULL;
        uint64_t z = s;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = z ^ (z >> 31);
    }
}
static double rng_u01(void) { return (double)(rng_next() >> 11) * (1.0 / 9007199254740992.0); }
static int rng_int(int n) { return (int)(rng_next() % (uint64_t)n); }

static void init_tables(void) {
    double u1 = 1.0 / (2.0 * cos(M_PI / 7.0));
    int idx = 0;
    for (int m = 0; m < 729; m++) {
        int tmp = m, wt = 0, d[D];
        for (int k = D - 1; k >= 0; k--) {
            d[k] = (tmp % 3) - 1;
            tmp /= 3;
            if (d[k] != 0) wt++;
        }
        if (wt == 0) continue;
        for (int k = 0; k < D; k++) nb_off[idx][k] = d[k];
        nb_wt[idx] = pow(u1, (double)wt);
        idx++;
    }
    for (int v = 0; v < N; v++) {
        int tmp = v;
        for (int k = D - 1; k >= 0; k--) {
            coords[v][k] = (uint8_t)(tmp % P);
            tmp /= P;
        }
    }
}

static inline int is_adj(int u, int v, double *w_out) {
    int wt = 0;
    for (int k = 0; k < D; k++) {
        int d = (int)coords[u][k] - (int)coords[v][k];
        if (d < 0) d = -d;
        if (d > 3) d = 7 - d;
        if (d > 1) return 0;
        if (d == 1) wt++;
    }
    if (wt == 0) return 0;
    static double wp[D + 1];
    static int inited = 0;
    if (!inited) {
        double u1 = 1.0 / (2.0 * cos(M_PI / 7.0));
        wp[0] = 1.0;
        for (int i = 1; i <= D; i++) wp[i] = wp[i - 1] * u1;
        inited = 1;
    }
    *w_out = wp[wt];
    return 1;
}

static uint8_t in_S[N];
static uint16_t deg[N];
static double field[N];
static int scnt[D][P];
static int S_list[4096];
static int S_pos[N];
static int S_sz = 0;
static long long cur_edges = 0;
static double cur_wsum = 0.0;

static void add_v(int v) {
    in_S[v] = 1;
    S_pos[v] = S_sz;
    S_list[S_sz++] = v;
    cur_edges += deg[v];
    cur_wsum += field[v];
    const uint8_t *cv = coords[v];
    for (int k = 0; k < D; k++) scnt[k][cv[k]]++;
    for (int i = 0; i < DEG; i++) {
        int w = 0;
        for (int k = 0; k < D; k++) {
            int c = (int)cv[k] + nb_off[i][k];
            if (c < 0) c = 6;
            else if (c > 6) c = 0;
            w += c * P7[k];
        }
        deg[w]++;
        field[w] += nb_wt[i];
    }
}

static void rem_v(int v) {
    in_S[v] = 0;
    int pos = S_pos[v];
    int last = S_list[--S_sz];
    if (pos < S_sz) {
        S_list[pos] = last;
        S_pos[last] = pos;
    }
    S_pos[v] = -1;
    const uint8_t *cv = coords[v];
    for (int k = 0; k < D; k++) scnt[k][cv[k]]--;
    for (int i = 0; i < DEG; i++) {
        int w = 0;
        for (int k = 0; k < D; k++) {
            int c = (int)cv[k] + nb_off[i][k];
            if (c < 0) c = 6;
            else if (c > 6) c = 0;
            w += c * P7[k];
        }
        deg[w]--;
        field[w] -= nb_wt[i];
    }
    cur_edges -= deg[v];
    cur_wsum -= field[v];
}

static void reset_state(void) {
    memset(in_S, 0, sizeof(in_S));
    memset(deg, 0, sizeof(deg));
    memset(field, 0, sizeof(field));
    memset(scnt, 0, sizeof(scnt));
    for (int i = 0; i < N; i++) S_pos[i] = -1;
    S_sz = 0;
    cur_edges = 0;
    cur_wsum = 0.0;
}

static int best_S[4096];
static int best_sz = 0;

/* Fast 1-1 / 1-2 plateau breakout from current 0-edge IS */
static void polish_is(int max_steps, int *tight_buf, int *tight_pos) {
    if (cur_edges != 0) return;
    int n_tight = 0;
    for (int v = 0; v < N; v++) tight_pos[v] = -1;
    for (int v = 0; v < N; v++) {
        if (!in_S[v] && deg[v] == 1) {
            tight_pos[v] = n_tight;
            tight_buf[n_tight++] = v;
        }
    }
    /* Greedy fill any 0-deg */
    for (int v = 0; v < N; v++) {
        if (!in_S[v] && deg[v] == 0) add_v(v);
    }
    if (S_sz > best_sz) {
        best_sz = S_sz;
        memcpy(best_S, S_list, (size_t)S_sz * sizeof(int));
    }

    int last_imp = 0;
    static int tabu[N];
    memset(tabu, 0, sizeof(tabu));
    /* Rebuild tight list cleanly after greedy fill */
    n_tight = 0;
    for (int v = 0; v < N; v++) tight_pos[v] = -1;
    for (int v = 0; v < N; v++) {
        if (!in_S[v] && deg[v] == 1) {
            tight_pos[v] = n_tight;
            tight_buf[n_tight++] = v;
        }
    }
    /* Helper macros would be messy; maintain tight list inline via swap helper */
    for (int step = 1; step <= max_steps; step++) {
        if (n_tight == 0) break;
        /* Sample up to 16 tight vertices, pick one whose swap opens a 0-deg neighbor or lowest tabu */
        int picked_v = -1, picked_u = -1;
        for (int s = 0; s < 16; s++) {
            int cand = tight_buf[rng_int(n_tight)];
            if (in_S[cand] || deg[cand] != 1) continue;
            if (tabu[cand] > step && s < 12) continue;
            picked_v = cand;
            break;
        }
        if (picked_v < 0) {
            int cand = tight_buf[rng_int(n_tight)];
            if (!in_S[cand] && deg[cand] == 1) picked_v = cand;
            else continue;
        }
        /* Find unique blocker u in N(picked_v) cap S */
        const uint8_t *cv = coords[picked_v];
        for (int i = 0; i < DEG; i++) {
            int w = 0;
            for (int k = 0; k < D; k++) {
                int c = (int)cv[k] + nb_off[i][k];
                if (c < 0) c = 6;
                else if (c > 6) c = 0;
                w += c * P7[k];
            }
            if (in_S[w]) { picked_u = w; break; }
        }
        if (picked_u < 0) continue;

        /* Remove u, add v, updating tight_buf for affected neighbors */
        const uint8_t *cu = coords[picked_u];
        rem_v(picked_u);
        add_v(picked_v);
        tabu[picked_u] = step + 10 + rng_int(20);

        /* Check neighbors of u for newly deg==0 free vertices */
        int added = 0;
        int free_cands[128];
        int n_free = 0;
        for (int i = 0; i < DEG; i++) {
            int w = 0;
            for (int k = 0; k < D; k++) {
                int c = (int)cu[k] + nb_off[i][k];
                if (c < 0) c = 6;
                else if (c > 6) c = 0;
                w += c * P7[k];
            }
            if (!in_S[w]) {
                if (deg[w] == 0 && n_free < 128) free_cands[n_free++] = w;
                else if (deg[w] == 1 && tight_pos[w] < 0) {
                    tight_pos[w] = n_tight;
                    tight_buf[n_tight++] = w;
                }
            }
        }
        if (n_free > 0) {
            /* Shuffle free_cands */
            for (int i = n_free - 1; i > 0; i--) {
                int j = rng_int(i + 1);
                int t = free_cands[i]; free_cands[i] = free_cands[j]; free_cands[j] = t;
            }
            for (int i = 0; i < n_free; i++) {
                int w = free_cands[i];
                if (!in_S[w] && deg[w] == 0) {
                    add_v(w);
                    added++;
                    const uint8_t *cw = coords[w];
                    for (int j = 0; j < DEG; j++) {
                        int z = 0;
                        for (int k = 0; k < D; k++) {
                            int c = (int)cw[k] + nb_off[j][k];
                            if (c < 0) c = 6;
                            else if (c > 6) c = 0;
                            z += c * P7[k];
                        }
                        if (!in_S[z] && deg[z] == 1 && tight_pos[z] < 0) {
                            tight_pos[z] = n_tight;
                            tight_buf[n_tight++] = z;
                        }
                    }
                }
            }
        }
        /* Periodically compact tight_buf */
        if ((step & 1023) == 0 || n_tight > 60000) {
            n_tight = 0;
            for (int v = 0; v < N; v++) {
                if (!in_S[v] && deg[v] == 1) {
                    tight_pos[v] = n_tight;
                    tight_buf[n_tight++] = v;
                } else {
                    tight_pos[v] = -1;
                }
            }
        }
        if (added > 0 && S_sz > best_sz) {
            best_sz = S_sz;
            memcpy(best_S, S_list, (size_t)S_sz * sizeof(int));
            last_imp = step;
        }
        /* Check neighbors of v for newly tight */
        if (step - last_imp > 15000 && added == 0) {
            /* Gentle escape: remove 3 random in S and greedily fill */
            int kick[3];
            for (int i = 0; i < 3 && S_sz > 0; i++) {
                int u = S_list[rng_int(S_sz)];
                kick[i] = u;
                rem_v(u);
                tabu[u] = step + 15;
            }
            for (int i = 0; i < 3; i++) {
                const uint8_t *ck = coords[kick[i]];
                for (int j = 0; j < DEG; j++) {
                    int w = 0;
                    for (int k = 0; k < D; k++) {
                        int c = (int)ck[k] + nb_off[j][k];
                        if (c < 0) c = 6;
                        else if (c > 6) c = 0;
                        w += c * P7[k];
                    }
                    if (!in_S[w] && deg[w] == 0) add_v(w);
                }
            }
            n_tight = 0;
            for (int v = 0; v < N; v++) {
                if (!in_S[v] && deg[v] == 1) {
                    tight_pos[v] = n_tight;
                    tight_buf[n_tight++] = v;
                } else {
                    tight_pos[v] = -1;
                }
            }
            last_imp = step;
        }
    }
}

/* Usage: d6_lovasz_homotopy <seed_file_or_RANDOM> <M_target> <gamma> <iters_per_stage> <polish_steps> <rng_seed> <out_file> */
int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s <seed_file|RANDOM> <M_target> <gamma> <iters_per_stage> <polish_steps> <rng_seed> <out_file>\n", argv[0]);
        return 1;
    }
    const char *seed_path = argv[1];
    int M_target = atoi(argv[2]);
    double gamma = atof(argv[3]);
    int iters_stage = atoi(argv[4]);
    int polish_steps = atoi(argv[5]);
    uint64_t rseed = strtoull(argv[6], NULL, 10);
    const char *out_path = argv[7];

    init_tables();
    rng_seed(rseed);
    reset_state();

    if (strcmp(seed_path, "RANDOM") != 0) {
        FILE *fp = fopen(seed_path, "r");
        if (!fp) { perror("open seed"); return 2; }
        int v;
        while (fscanf(fp, "%d", &v) == 1) {
            if (v >= 0 && v < N && !in_S[v]) add_v(v);
        }
        fclose(fp);
    }
    /* Inflate randomly up to M_target */
    while (S_sz < M_target) {
        int v = rng_int(N);
        if (!in_S[v]) add_v(v);
    }
    /* Trim if larger */
    while (S_sz > M_target) {
        rem_v(S_list[rng_int(S_sz)]);
    }

    const int n_stages = 5;
    const double betas[5]  = {0.0, 0.5, 2.0, 8.0, 32.0};
    const double t_hi[5]   = {0.8, 0.8, 1.2, 2.5, 6.0};
    const double t_lo[5]   = {0.05, 0.05, 0.08, 0.15, 0.20};
    const double target_sc = (double)M_target / 7.0;

    long long best_stage_edges = cur_edges;
    double best_stage_wsum = cur_wsum;

    for (int st = 0; st < n_stages; st++) {
        double beta = betas[st];
        for (int it = 0; it < iters_stage; it++) {
            double frac = (double)it / (double)(iters_stage > 1 ? iters_stage - 1 : 1);
            double temp = t_hi[st] * pow(t_lo[st] / t_hi[st], frac);

            /* Pick u in S (prefer conflicted vertices when beta > 0) */
            int u;
            if (beta > 0.0 && cur_edges > 0 && rng_u01() < 0.75) {
                /* Sample 4, take highest deg (or random conflicted) */
                u = S_list[rng_int(S_sz)];
                int ud = deg[u];
                for (int t = 0; t < 3; t++) {
                    int cand = S_list[rng_int(S_sz)];
                    if (deg[cand] > ud) { u = cand; ud = deg[cand]; }
                }
            } else {
                u = S_list[rng_int(S_sz)];
            }

            /* Pick v not in S (prefer low deg/field when beta > 0) */
            int v;
            int n_samp = (beta >= 2.0) ? 4 : 1;
            v = rng_int(N);
            while (in_S[v]) v = rng_int(N);
            double v_sc = field[v] + beta * (double)deg[v];
            for (int t = 1; t < n_samp; t++) {
                int cand = rng_int(N);
                while (in_S[cand]) cand = rng_int(N);
                double cs = field[cand] + beta * (double)deg[cand];
                if (cs < v_sc) { v = cand; v_sc = cs; }
            }

            double w_uv = 0.0;
            int adj_uv = is_adj(u, v, &w_uv);
            int d_deg = (int)deg[v] - (int)deg[u] - adj_uv;
            double d_w = field[v] - field[u] - w_uv;
            double dE = d_w + beta * (double)d_deg;

            if (gamma > 0.0) {
                const uint8_t *cu = coords[u];
                const uint8_t *cv = coords[v];
                double d_bal = 0.0;
                for (int k = 0; k < D; k++) {
                    if (cu[k] != cv[k]) {
                        double du = (double)scnt[k][cu[k]] - target_sc;
                        double dv = (double)scnt[k][cv[k]] - target_sc;
                        d_bal += (1.0 - 2.0 * du) + (1.0 + 2.0 * dv);
                    }
                }
                dE += gamma * d_bal;
            }

            if (dE <= 0.0 || rng_u01() < exp(-dE / temp)) {
                rem_v(u);
                add_v(v);
                if (cur_edges == 0) {
                    /* Early win! Record immediately */
                    if (S_sz > best_sz) {
                        best_sz = S_sz;
                        memcpy(best_S, S_list, (size_t)S_sz * sizeof(int));
                    }
                    break;
                }
            }
        }
        if (st == 0) {
            best_stage_wsum = cur_wsum;
        }
        if (cur_edges < best_stage_edges) best_stage_edges = cur_edges;
        if (cur_edges == 0) break;
    }

    int final_edges_before_prune = (int)cur_edges;
    double final_wsum_before_prune = cur_wsum;
    /* Compute final axis slice span before pruning */
    int max_span_before = 0;
    for (int k = 0; k < D; k++) {
        int mn = 100000, mx = -1;
        for (int r = 0; r < P; r++) {
            if (scnt[k][r] < mn) mn = scnt[k][r];
            if (scnt[k][r] > mx) mx = scnt[k][r];
        }
        if (mx - mn > max_span_before) max_span_before = mx - mn;
    }

    /* Minimum-Lovasz-conflict greedy pruning to 0 edges */
    while (cur_edges > 0) {
        int worst = -1;
        double worst_sc = -1.0;
        for (int i = 0; i < S_sz; i++) {
            int u = S_list[i];
            if (deg[u] > 0) {
                double sc = (double)deg[u] + 0.25 * field[u] + 1e-6 * rng_u01();
                if (sc > worst_sc) { worst_sc = sc; worst = u; }
            }
        }
        if (worst < 0) break;
        rem_v(worst);
    }

    int pruned_sz = S_sz;
    static int tight_buf[N];
    static int tight_pos[N];
    polish_is(polish_steps, tight_buf, tight_pos);

    /* Final strict check */
    if (best_sz == 0) {
        best_sz = S_sz;
        memcpy(best_S, S_list, (size_t)S_sz * sizeof(int));
    }
    reset_state();
    for (int i = 0; i < best_sz; i++) add_v(best_S[i]);
    if (cur_edges != 0) {
        fprintf(stderr, "ERROR: output IS has %lld edges!\n", cur_edges);
        return 3;
    }

    FILE *out = fopen(out_path, "w");
    if (!out) { perror("open out"); return 4; }
    fprintf(out, "%d %d %d %.6f %.6f %d\n",
            best_sz, pruned_sz, final_edges_before_prune,
            best_stage_wsum, final_wsum_before_prune, max_span_before);
    for (int i = 0; i < best_sz; i++) {
        fprintf(out, "%d\n", best_S[i]);
    }
    fclose(out);
    return 0;
}
