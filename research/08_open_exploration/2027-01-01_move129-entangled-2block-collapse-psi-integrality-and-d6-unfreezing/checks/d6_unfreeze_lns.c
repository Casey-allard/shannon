/* Single-threaded C99 zero-matmul LNS/SA solver for C_7^{box 6} (N = 117,649).
 * Uses uint8_t incremental conflict counters (max possible degree hit <= 729; in any IS max_hit <= 64 < 255).
 * Usage:
 *   d6_unfreeze_lns <mode: melt|balanced> <seed_file> <out_file> <seconds> <rng_seed>
 * seed_file format: lines of 6 space-separated integers in 0..6 (or "RANDOM" for fresh start).
 */
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N_VERTS 117649
#define D_DIM 6

static const int32_t STRIDE[D_DIM] = {16807, 2401, 343, 49, 7, 1};
static uint8_t ADD_MOD7[7][3];

static uint8_t hits[N_VERTS];
static uint8_t in_set[N_VERTS];
static int32_t cur_list[N_VERTS];
static int32_t cur_pos[N_VERTS];
static int cur_M = 0;

static int32_t best_list[N_VERTS];
static int best_M = 0;
static int32_t snap_list[N_VERTS];
static int snap_M = 0;

static uint8_t c_tab[N_VERTS][D_DIM];
static int slice_cnt[7]; /* axis-0 slice distribution */

/* Fast xorshift64* PRNG */
static uint64_t rng_state = 12901290ULL;
static inline uint64_t rng_next(void) {
    uint64_t x = rng_state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng_state = x;
    return x * 2685821657736338717ULL;
}
static inline int rng_int(int bound) {
    return (int)(rng_next() % (uint64_t)bound);
}
static inline double rng_dbl(void) {
    return (rng_next() >> 11) * (1.0 / 9007199254740992.0);
}

static void init_tables(void) {
    for (int c = 0; c < 7; c++) {
        ADD_MOD7[c][0] = (uint8_t)((c + 6) % 7);
        ADD_MOD7[c][1] = (uint8_t)c;
        ADD_MOD7[c][2] = (uint8_t)((c + 1) % 7);
    }
    for (int v = 0; v < N_VERTS; v++) {
        int t = v;
        for (int k = D_DIM - 1; k >= 0; k--) {
            c_tab[v][k] = (uint8_t)(t % 7);
            t /= 7;
        }
    }
}

static inline int is_adj_closed(int32_t u, int32_t v) {
    for (int k = 0; k < D_DIM; k++) {
        int d = (int)c_tab[u][k] - (int)c_tab[v][k];
        if (d < 0) d = -d;
        if (d > 1 && d < 6) return 0;
    }
    return 1;
}

static inline void add_vertex(int32_t v) {
    assert(hits[v] == 0 && in_set[v] == 0);
    in_set[v] = 1;
    cur_pos[v] = cur_M;
    cur_list[cur_M++] = v;
    slice_cnt[c_tab[v][0]]++;

    int32_t o0[3], o1[3], o2[3], o3[3], o4[3], o5[3];
    for (int i = 0; i < 3; i++) {
        o0[i] = (int32_t)ADD_MOD7[c_tab[v][0]][i] * 16807;
        o1[i] = (int32_t)ADD_MOD7[c_tab[v][1]][i] * 2401;
        o2[i] = (int32_t)ADD_MOD7[c_tab[v][2]][i] * 343;
        o3[i] = (int32_t)ADD_MOD7[c_tab[v][3]][i] * 49;
        o4[i] = (int32_t)ADD_MOD7[c_tab[v][4]][i] * 7;
        o5[i] = (int32_t)ADD_MOD7[c_tab[v][5]][i];
    }
    for (int i0 = 0; i0 < 3; i0++) {
        int32_t s0 = o0[i0];
        for (int i1 = 0; i1 < 3; i1++) {
            int32_t s1 = s0 + o1[i1];
            for (int i2 = 0; i2 < 3; i2++) {
                int32_t s2 = s1 + o2[i2];
                for (int i3 = 0; i3 < 3; i3++) {
                    int32_t s3 = s2 + o3[i3];
                    for (int i4 = 0; i4 < 3; i4++) {
                        int32_t s4 = s3 + o4[i4];
                        hits[s4 + o5[0]]++;
                        hits[s4 + o5[1]]++;
                        hits[s4 + o5[2]]++;
                    }
                }
            }
        }
    }
}

static inline void rem_vertex(int32_t v) {
    assert(in_set[v] == 1);
    in_set[v] = 0;
    slice_cnt[c_tab[v][0]]--;
    int pos = cur_pos[v];
    int32_t last = cur_list[--cur_M];
    cur_list[pos] = last;
    cur_pos[last] = pos;

    int32_t o0[3], o1[3], o2[3], o3[3], o4[3], o5[3];
    for (int i = 0; i < 3; i++) {
        o0[i] = (int32_t)ADD_MOD7[c_tab[v][0]][i] * 16807;
        o1[i] = (int32_t)ADD_MOD7[c_tab[v][1]][i] * 2401;
        o2[i] = (int32_t)ADD_MOD7[c_tab[v][2]][i] * 343;
        o3[i] = (int32_t)ADD_MOD7[c_tab[v][3]][i] * 49;
        o4[i] = (int32_t)ADD_MOD7[c_tab[v][4]][i] * 7;
        o5[i] = (int32_t)ADD_MOD7[c_tab[v][5]][i];
    }
    for (int i0 = 0; i0 < 3; i0++) {
        int32_t s0 = o0[i0];
        for (int i1 = 0; i1 < 3; i1++) {
            int32_t s1 = s0 + o1[i1];
            for (int i2 = 0; i2 < 3; i2++) {
                int32_t s2 = s1 + o2[i2];
                for (int i3 = 0; i3 < 3; i3++) {
                    int32_t s3 = s2 + o3[i3];
                    for (int i4 = 0; i4 < 3; i4++) {
                        int32_t s4 = s3 + o4[i4];
                        hits[s4 + o5[0]]--;
                        hits[s4 + o5[1]]--;
                        hits[s4 + o5[2]]--;
                    }
                }
            }
        }
    }
}

static inline int collect_freed_in_box(int32_t v, int32_t *buf, int cap) {
    int n = 0;
    int32_t o0[3], o1[3], o2[3], o3[3], o4[3], o5[3];
    for (int i = 0; i < 3; i++) {
        o0[i] = (int32_t)ADD_MOD7[c_tab[v][0]][i] * 16807;
        o1[i] = (int32_t)ADD_MOD7[c_tab[v][1]][i] * 2401;
        o2[i] = (int32_t)ADD_MOD7[c_tab[v][2]][i] * 343;
        o3[i] = (int32_t)ADD_MOD7[c_tab[v][3]][i] * 49;
        o4[i] = (int32_t)ADD_MOD7[c_tab[v][4]][i] * 7;
        o5[i] = (int32_t)ADD_MOD7[c_tab[v][5]][i];
    }
    for (int i0 = 0; i0 < 3; i0++) {
        int32_t s0 = o0[i0];
        for (int i1 = 0; i1 < 3; i1++) {
            int32_t s1 = s0 + o1[i1];
            for (int i2 = 0; i2 < 3; i2++) {
                int32_t s2 = s1 + o2[i2];
                for (int i3 = 0; i3 < 3; i3++) {
                    int32_t s3 = s2 + o3[i3];
                    for (int i4 = 0; i4 < 3; i4++) {
                        int32_t s4 = s3 + o4[i4];
                        for (int i5 = 0; i5 < 3; i5++) {
                            int32_t u = s4 + o5[i5];
                            if (hits[u] == 0 && n < cap) buf[n++] = u;
                        }
                    }
                }
            }
        }
    }
    return n;
}

static void save_best(void) {
    if (cur_M > best_M) {
        best_M = cur_M;
        memcpy(best_list, cur_list, (size_t)cur_M * sizeof(int32_t));
    }
}

static void take_snap(void) {
    snap_M = cur_M;
    memcpy(snap_list, cur_list, (size_t)cur_M * sizeof(int32_t));
}

static void restore_snap(void) {
    memset(hits, 0, sizeof(hits));
    memset(in_set, 0, sizeof(in_set));
    memset(slice_cnt, 0, sizeof(slice_cnt));
    cur_M = 0;
    for (int i = 0; i < snap_M; i++) {
        add_vertex(snap_list[i]);
    }
}

static void polish_1to2(void) {
    int32_t fbuf[729];
    int improved = 1;
    while (improved) {
        improved = 0;
        int start = rng_int(cur_M);
        for (int s = 0; s < cur_M; s++) {
            int idx = (start + s) % cur_M;
            int32_t v = cur_list[idx];
            rem_vertex(v);
            int nf = collect_freed_in_box(v, fbuf, 729);
            int found = 0;
            for (int i = 0; i < nf && !found; i++) {
                for (int j = i + 1; j < nf; j++) {
                    if (!is_adj_closed(fbuf[i], fbuf[j])) {
                        add_vertex(fbuf[i]);
                        add_vertex(fbuf[j]);
                        /* Also greedily absorb any extra freed vertex! */
                        for (int k = j + 1; k < nf; k++) {
                            if (hits[fbuf[k]] == 0) add_vertex(fbuf[k]);
                        }
                        found = 1;
                        improved = 1;
                        break;
                    }
                }
            }
            if (!found) {
                add_vertex(v);
            }
        }
    }
    save_best();
}

static void fill_from_freed(int32_t *dropped, int ndrop, int slice_balance_mode) {
    static int32_t cand[16384];
    int nc = 0;
    static uint8_t seen[N_VERTS];
    for (int d = 0; d < ndrop; d++) {
        int32_t v = dropped[d];
        int32_t o0[3], o1[3], o2[3], o3[3], o4[3], o5[3];
        for (int i = 0; i < 3; i++) {
            o0[i] = (int32_t)ADD_MOD7[c_tab[v][0]][i] * 16807;
            o1[i] = (int32_t)ADD_MOD7[c_tab[v][1]][i] * 2401;
            o2[i] = (int32_t)ADD_MOD7[c_tab[v][2]][i] * 343;
            o3[i] = (int32_t)ADD_MOD7[c_tab[v][3]][i] * 49;
            o4[i] = (int32_t)ADD_MOD7[c_tab[v][4]][i] * 7;
            o5[i] = (int32_t)ADD_MOD7[c_tab[v][5]][i];
        }
        for (int i0 = 0; i0 < 3; i0++) {
            int32_t s0 = o0[i0];
            for (int i1 = 0; i1 < 3; i1++) {
                int32_t s1 = s0 + o1[i1];
                for (int i2 = 0; i2 < 3; i2++) {
                    int32_t s2 = s1 + o2[i2];
                    for (int i3 = 0; i3 < 3; i3++) {
                        int32_t s3 = s2 + o3[i3];
                        for (int i4 = 0; i4 < 3; i4++) {
                            int32_t s4 = s3 + o4[i4];
                            for (int i5 = 0; i5 < 3; i5++) {
                                int32_t u = s4 + o5[i5];
                                if (hits[u] == 0 && !seen[u] && nc < 16384) {
                                    seen[u] = 1;
                                    cand[nc++] = u;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    /* Shuffle candidates */
    for (int i = nc - 1; i > 0; i--) {
        int j = rng_int(i + 1);
        int32_t tmp = cand[i];
        cand[i] = cand[j];
        cand[j] = tmp;
    }
    if (slice_balance_mode) {
        /* Prefer starved axis-0 slices first (slice_cnt < 160) */
        for (int i = 0; i < nc; i++) {
            int32_t u = cand[i];
            if (hits[u] == 0 && slice_cnt[c_tab[u][0]] < 158) {
                add_vertex(u);
            }
        }
    }
    /* First pass: greedy skip of dropped vertices with 70% probability to escape local basin */
    for (int i = 0; i < nc; i++) {
        int32_t u = cand[i];
        if (hits[u] == 0) add_vertex(u);
    }
    for (int i = 0; i < nc; i++) seen[cand[i]] = 0;
}

static inline int l1_torus_dist(int32_t u, int32_t v) {
    int s = 0;
    for (int k = 0; k < D_DIM; k++) {
        int d = (int)c_tab[u][k] - (int)c_tab[v][k];
        if (d < 0) d = -d;
        if (d > 3) d = 7 - d;
        s += d;
    }
    return s;
}

static void random_balanced_init(void) {
    memset(hits, 0, sizeof(hits));
    memset(in_set, 0, sizeof(in_set));
    memset(slice_cnt, 0, sizeof(slice_cnt));
    cur_M = 0;
    static int32_t order[N_VERTS];
    for (int i = 0; i < N_VERTS; i++) order[i] = i;
    for (int i = N_VERTS - 1; i > 0; i--) {
        int j = rng_int(i + 1);
        int32_t tmp = order[i];
        order[i] = order[j];
        order[j] = tmp;
    }
    for (int i = 0; i < N_VERTS; i++) {
        if (hits[order[i]] == 0) add_vertex(order[i]);
    }
    polish_1to2();
}

static void verify_best(void) {
    for (int i = 0; i < best_M; i++) {
        for (int j = i + 1; j < best_M; j++) {
            assert(!is_adj_closed(best_list[i], best_list[j]));
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <melt|balanced> <seed_file|RANDOM> <out_file> <seconds> <rng_seed>\n", argv[0]);
        return 2;
    }
    const char *mode = argv[1];
    const char *seed_path = argv[2];
    const char *out_path = argv[3];
    double max_sec = atof(argv[4]);
    rng_state = strtoull(argv[5], NULL, 10) | 1ULL;
    int is_melt = (strcmp(mode, "melt") == 0);

    init_tables();
    memset(hits, 0, sizeof(hits));
    memset(in_set, 0, sizeof(in_set));
    memset(slice_cnt, 0, sizeof(slice_cnt));

    if (strcmp(seed_path, "RANDOM") == 0) {
        random_balanced_init();
    } else {
        FILE *fp = fopen(seed_path, "r");
        assert(fp != NULL);
        int c[6];
        while (fscanf(fp, "%d %d %d %d %d %d", &c[0], &c[1], &c[2], &c[3], &c[4], &c[5]) == 6) {
            int32_t v = 0;
            for (int k = 0; k < 6; k++) v += c[k] * STRIDE[k];
            add_vertex(v);
        }
        fclose(fp);
    }
    int init_M = cur_M;
    save_best();
    polish_1to2();

    clock_t t_start = clock();
    int32_t dropped[64];
    long iters = 0, accepts = 0, improves = 0;
    double temp = is_melt ? 1.8 : 2.2;
    int last_best = best_M;

    while (1) {
        if ((iters & 127) == 0) {
            double elapsed = (double)(clock() - t_start) / (double)CLOCKS_PER_SEC;
            if (elapsed >= max_sec) break;
            /* Periodic restart from best_list every ~1500 iters to stay productive */
            if (iters > 0 && (iters % 2048 == 0)) {
                memset(hits, 0, sizeof(hits));
                memset(in_set, 0, sizeof(in_set));
                memset(slice_cnt, 0, sizeof(slice_cnt));
                cur_M = 0;
                for (int i = 0; i < best_M; i++) add_vertex(best_list[i]);
                temp = is_melt ? (1.0 + 1.5 * rng_dbl()) : (1.2 + 1.8 * rng_dbl());
            }
        }
        iters++;
        take_snap();

        /* Pick cavity size r in [3, 18] */
        int r = 3 + rng_int(is_melt ? 14 : 18);
        if (r > cur_M) r = cur_M;
        int nd = 0;

        /* Pick center vertex (in melt mode, 50% biased toward overcrowded axis-0 slices) */
        int32_t center = cur_list[rng_int(cur_M)];
        if (is_melt && rng_int(2) == 0) {
            for (int tr = 0; tr < 8; tr++) {
                int32_t cand = cur_list[rng_int(cur_M)];
                if (slice_cnt[c_tab[cand][0]] > 165) {
                    center = cand;
                    break;
                }
            }
        }

        /* Select r-1 nearest IS vertices to center using a tiny scan over cur_list */
        static int32_t sel_d[64];
        dropped[0] = center;
        sel_d[0] = 0;
        nd = 1;
        int rad = 2 + rng_int(3); /* L1 radius 2..4 */
        for (int i = 0; i < cur_M && nd < r; i++) {
            int32_t u = cur_list[i];
            if (u == center) continue;
            int d = l1_torus_dist(center, u);
            if (d <= rad) {
                dropped[nd] = u;
                sel_d[nd] = d;
                nd++;
            }
        }
        /* Top up randomly if needed */
        while (nd < r) {
            int32_t u = cur_list[rng_int(cur_M)];
            int dup = 0;
            for (int j = 0; j < nd; j++) if (dropped[j] == u) { dup = 1; break; }
            if (!dup) dropped[nd++] = u;
        }
        (void)sel_d;

        for (int j = 0; j < nd; j++) rem_vertex(dropped[j]);
        fill_from_freed(dropped, nd, is_melt && (iters % 3 == 0));

        /* Polish only if close to or above snap_M */
        if (cur_M >= snap_M - 1) polish_1to2();

        int delta = cur_M - snap_M;
        if (cur_M > last_best) {
            last_best = cur_M;
            improves++;
            save_best();
        }
        if (delta >= 0 || rng_dbl() < exp((double)delta / temp)) {
            accepts++;
        } else {
            restore_snap();
        }
        temp *= 0.9998;
        if (temp < 0.35) temp = 0.35;
    }

    verify_best();
    FILE *out = fopen(out_path, "w");
    assert(out != NULL);
    for (int i = 0; i < best_M; i++) {
        int32_t v = best_list[i];
        fprintf(out, "%d %d %d %d %d %d\n",
                c_tab[v][0], c_tab[v][1], c_tab[v][2],
                c_tab[v][3], c_tab[v][4], c_tab[v][5]);
    }
    fclose(out);
    double elapsed = (double)(clock() - t_start) / (double)CLOCKS_PER_SEC;
    printf("MODE=%s init_M=%d best_M=%d iters=%ld accepts=%ld improves=%ld elapsed=%.2f\n",
           mode, init_M, best_M, iters, accepts, improves, elapsed);
    return 0;
}
