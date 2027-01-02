/*
 * Move 146 Track 1 — Single-threaded C99 Hard-diag!=0 Row-Level WalkSAT
 * with EXACT K-Pivot Gauge Clamping for F_2 / F_3 Haemers Fitting Matrices.
 *
 * Input format:
 *   p N r
 *   k piv_0 piv_1 ... piv_{k-1}   (zero-clique K of size k <= r)
 *   zdeg_0 v_0 v_1 ...
 *   ...
 *
 * Hard invariants at EVERY step:
 *   - U[K[c]] = W[K[c]] = e_c forever.
 *   - For non-pivot i, only columns in free_mask[i] are nonzero.
 *   - For non-pivot i, dot(U[i], W[i]) != 0 mod p ALWAYS (diag_err == 0!).
 *
 * Strictly single-threaded. Compile:
 *   clang -O3 -std=c99 -Wall -Wextra -Werror ff_noncirc_minrk.c -lm -o scratch/ff_noncirc_minrk
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAX_R 24
#define MAX_N 256
#define MAX_ZDEG 128
#define MAX_ENUM_F2 64
#define MAX_ENUM_F3 512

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

static int g_p = 2, g_n = 0, g_r = 0, g_k = 0;
static int piv_verts[MAX_R];
static int is_piv[MAX_N];
static int piv_col[MAX_N];
static int zdeg[MAX_N];
static int zadj[MAX_N][MAX_ZDEG];
static int np_zdeg[MAX_N];
static int np_zadj[MAX_N][MAX_ZDEG];
static int np_list[MAX_N];
static int n_np = 0;
static uint32_t free_mask[MAX_N];
static int free_cols[MAX_N][MAX_R];
static int n_free[MAX_N];

typedef struct { uint32_t p, n; } vec3_t;

static inline int dot_f2(uint32_t a, uint32_t b) {
    return __builtin_parity(a & b);
}

static inline int dot_f3(vec3_t a, vec3_t b) {
    int same = __builtin_popcount((a.p & b.p) | (a.n & b.n));
    int diff = __builtin_popcount((a.p & b.n) | (a.n & b.p));
    int v = (same - diff) % 3;
    if (v < 0) v += 3;
    return v;
}

static inline void vec3_set(vec3_t *v, int k, int val) {
    uint32_t bit = 1u << k;
    v->p &= ~bit; v->n &= ~bit;
    if (val == 1) v->p |= bit;
    else if (val == 2) v->n |= bit;
}

static inline int vec3_get(vec3_t v, int k) {
    uint32_t bit = 1u << k;
    if (v.p & bit) return 1;
    if (v.n & bit) return 2;
    return 0;
}

static inline vec3_t scale_d_f3(vec3_t u, uint32_t d2_mask) {
    vec3_t w;
    uint32_t keep = ~d2_mask;
    w.p = (u.p & keep) | (u.n & d2_mask);
    w.n = (u.n & keep) | (u.p & d2_mask);
    return w;
}

/* Bad-list helpers */
static int bad_list[MAX_N], bad_pos[MAX_N], bad_n = 0;

static inline void bad_set(int v, int e) {
    int p = bad_pos[v];
    if (e > 0 && p == -1) {
        bad_pos[v] = bad_n;
        bad_list[bad_n++] = v;
    } else if (e == 0 && p != -1) {
        int last = bad_list[--bad_n];
        if (p < bad_n) { bad_list[p] = last; bad_pos[last] = p; }
        bad_pos[v] = -1;
    }
}

/* ==================== Full Verification (ALL N vertices incl. K) ==================== */
static int eval_full_f2(const uint32_t *U, const uint32_t *W, int *de_out, int *oe_out) {
    int de = 0, oe = 0;
    for (int i = 0; i < g_n; i++) {
        if (dot_f2(U[i], W[i]) == 0) de++;
        int zd = zdeg[i];
        uint32_t ui = U[i];
        for (int k = 0; k < zd; k++) {
            if (dot_f2(ui, W[zadj[i][k]])) oe++;
        }
    }
    *de_out = de; *oe_out = oe;
    return de * 4 + oe;
}

static int eval_full_f3(const vec3_t *U, const vec3_t *W, int *de_out, int *oe_out) {
    int de = 0, oe = 0;
    for (int i = 0; i < g_n; i++) {
        if (dot_f3(U[i], W[i]) == 0) de++;
        int zd = zdeg[i];
        vec3_t ui = U[i];
        for (int k = 0; k < zd; k++) {
            if (dot_f3(ui, W[zadj[i][k]]) != 0) oe++;
        }
    }
    *de_out = de; *oe_out = oe;
    return de * 4 + oe;
}

/* ==================== F_2 Hard-diag!=0 Row-Level WalkSAT ==================== */
static uint32_t valid_f2[MAX_N][MAX_ENUM_F2];
static int n_valid_f2[MAX_N];

static inline int off_err_u_f2(int i, uint32_t ui, const uint32_t *W) {
    int e = 0, zd = np_zdeg[i];
    for (int k = 0; k < zd; k++) {
        if (dot_f2(ui, W[np_zadj[i][k]])) e++;
    }
    return e;
}

static inline int row_off_err_np_f2(int i, const uint32_t *U, const uint32_t *W, int sym) {
    if (sym) return off_err_u_f2(i, U[i], U);
    int e = 0, zd = np_zdeg[i];
    uint32_t ui = U[i], wi = W[i];
    for (int k = 0; k < zd; k++) {
        int j = np_zadj[i][k];
        if (dot_f2(ui, W[j])) e++;
        if (dot_f2(U[j], wi)) e++;
    }
    return e;
}

static void prebuild_valid_f2(void) {
    for (int idx = 0; idx < n_np; idx++) {
        int i = np_list[idx];
        int nf = n_free[i];
        if (nf <= 6) {
            int nv = 0;
            int lim = 1 << nf;
            for (int m = 1; m < lim; m++) {
                if (__builtin_parity((uint32_t)m) == 0) continue; /* need odd weight */
                uint32_t x = 0;
                for (int t = 0; t < nf; t++) {
                    if ((m >> t) & 1) x |= (1u << free_cols[i][t]);
                }
                valid_f2[i][nv++] = x;
            }
            n_valid_f2[i] = nv;
        } else {
            n_valid_f2[i] = -1;
        }
    }
}

static uint32_t random_valid_row_f2(int i, uint32_t fixed_other, int sym) {
    if (sym) {
        if (n_valid_f2[i] > 0) return valid_f2[i][rng_int(n_valid_f2[i])];
        int nf = n_free[i];
        uint32_t x = 0;
        for (int t = 0; t < nf; t++) if (rng_int(2)) x |= (1u << free_cols[i][t]);
        if (dot_f2(x, x) == 0) x ^= (1u << free_cols[i][rng_int(nf)]);
        return x;
    } else {
        int nf = n_free[i];
        /* Rejection sample until dot(x, fixed_other) == 1 */
        for (int tries = 0; tries < 64; tries++) {
            uint32_t x = 0;
            for (int t = 0; t < nf; t++) if (rng_int(2)) x |= (1u << free_cols[i][t]);
            if (dot_f2(x, fixed_other)) return x;
        }
        /* Fallback: flip one bit where fixed_other has 1 inside free_cols[i] */
        for (int t = 0; t < nf; t++) {
            uint32_t bit = 1u << free_cols[i][t];
            if (fixed_other & bit) return bit;
        }
        return 1u << free_cols[i][0];
    }
}

static int g_has_warm = 0;
static int g_warm_n = 0;
static uint32_t g_warm_u2[MAX_N], g_warm_w2[MAX_N];
static vec3_t g_warm_u3[MAX_N], g_warm_w3[MAX_N];
static int g_warm_sym = 0;
static uint32_t g_warm_d2_mask = 0;

static void load_warm_dump(const char *path) {
    if (!path || path[0] == '\0') return;
    FILE *fp = fopen(path, "r");
    if (!fp) return;
    int p0 = 0, n0 = 0, r0 = 0;
    if (fscanf(fp, "%d %d %d", &p0, &n0, &r0) != 3 || p0 != g_p || r0 != g_r || n0 <= 0 || n0 > g_n) {
        fclose(fp); return;
    }
    g_warm_n = n0;
    if (g_p == 2) {
        for (int i = 0; i < n0; i++) {
            uint32_t v = 0;
            for (int k = 0; k < r0; k++) { int b = 0; if (fscanf(fp, "%d", &b) != 1) { fclose(fp); return; } if (b) v |= (1u << k); }
            g_warm_u2[i] = v;
        }
        for (int i = 0; i < n0; i++) {
            uint32_t v = 0;
            for (int k = 0; k < r0; k++) { int b = 0; if (fscanf(fp, "%d", &b) != 1) { fclose(fp); return; } if (b) v |= (1u << k); }
            g_warm_w2[i] = v;
        }
        g_warm_sym = 1;
        for (int i = 0; i < n0; i++) if (g_warm_u2[i] != g_warm_w2[i]) { g_warm_sym = 0; break; }
    } else {
        for (int i = 0; i < n0; i++) {
            vec3_t v = {0, 0};
            for (int k = 0; k < r0; k++) { int b = 0; if (fscanf(fp, "%d", &b) != 1) { fclose(fp); return; } if (b) vec3_set(&v, k, b); }
            g_warm_u3[i] = v;
        }
        for (int i = 0; i < n0; i++) {
            vec3_t v = {0, 0};
            for (int k = 0; k < r0; k++) { int b = 0; if (fscanf(fp, "%d", &b) != 1) { fclose(fp); return; } if (b) vec3_set(&v, k, b); }
            g_warm_w3[i] = v;
        }
        /* Detect signed-symmetric D for warm-start F_3 */
        g_warm_sym = 1; g_warm_d2_mask = 0;
        uint32_t seen_mask = 0;
        for (int i = 0; i < n0 && g_warm_sym; i++) {
            for (int k = 0; k < r0; k++) {
                int uk = vec3_get(g_warm_u3[i], k), wk = vec3_get(g_warm_w3[i], k);
                if (uk == 0 && wk == 0) continue;
                if (uk == 0 || wk == 0) { g_warm_sym = 0; break; }
                int d2 = (uk != wk) ? 1 : 0;
                uint32_t bit = 1u << k;
                if ((seen_mask & bit) && (((g_warm_d2_mask >> k) & 1u) != (uint32_t)d2)) {
                    g_warm_sym = 0; break;
                }
                seen_mask |= bit;
                if (d2) g_warm_d2_mask |= bit;
            }
        }
    }
    fclose(fp);
    g_has_warm = 1;
}

static int run_f2(double time_limit, uint64_t seed, const char *dump_path) {
    rng_seed(seed);
    prebuild_valid_f2();

    uint32_t U[MAX_N], W[MAX_N], bestU[MAX_N], bestW[MAX_N];
    int best_E = 1000000000, best_de = 1000000, best_oe = 1000000;
    int total_steps = 0, restarts = 0;
    double t0 = now_sec();

    int walk_iters = (g_n <= 60) ? 5000 : 12000;
    double p_start = 0.25, p_end = 0.15;

    while (now_sec() - t0 < time_limit && best_E > 0) {
        int use_warm = g_has_warm && (restarts < 3);
        int warm_idx = restarts;
        int mode = restarts % 5;
        restarts++;
        int one_hot = (!use_warm) && (mode == 4);
        int sym = use_warm ? g_warm_sym : (mode == 0 || mode == 1 || one_hot);
        int sparse_init = (mode == 0 || mode == 2 || one_hot);
        int cur_walk_iters = one_hot ? 15000 : walk_iters;

        for (int i = 0; i < g_n; i++) {
            if (is_piv[i]) {
                U[i] = W[i] = (1u << piv_col[i]);
            } else if (use_warm && i < g_warm_n && !(warm_idx > 0 && rng_int(10) == 0)) {
                U[i] = g_warm_u2[i] & free_mask[i];
                W[i] = g_warm_w2[i] & free_mask[i];
                if (dot_f2(U[i], W[i]) == 0) {
                    if (sym) { U[i] = random_valid_row_f2(i, 0, 1); W[i] = U[i]; }
                    else { U[i] = random_valid_row_f2(i, free_mask[i], 1); W[i] = random_valid_row_f2(i, U[i], 0); }
                }
            } else if (n_free[i] == 0) {
                U[i] = W[i] = 0;
            } else if (sparse_init && !use_warm) {
                uint32_t e = 1u << free_cols[i][rng_int(n_free[i])];
                U[i] = W[i] = e;
            } else if (sym) {
                U[i] = random_valid_row_f2(i, 0, 1);
                W[i] = U[i];
            } else {
                U[i] = random_valid_row_f2(i, free_mask[i], 1);
                W[i] = random_valid_row_f2(i, U[i], 0);
            }
        }

        /* Build bad_list */
        bad_n = 0;
        for (int i = 0; i < g_n; i++) bad_pos[i] = -1;
        int cur_oe = 0;
        for (int idx = 0; idx < n_np; idx++) {
            int i = np_list[idx];
            int re = row_off_err_np_f2(i, U, W, sym);
            bad_set(i, re);
            cur_oe += off_err_u_f2(i, U[i], W);
        }
        if (cur_oe < best_E) {
            int de2, oe2;
            int fe = eval_full_f2(U, W, &de2, &oe2);
            if (fe < best_E) {
                best_E = fe; best_de = de2; best_oe = oe2;
                memcpy(bestU, U, sizeof(U)); memcpy(bestW, W, sizeof(W));
            }
        }

        uint32_t cands[80];
        for (int it = 0; it < cur_walk_iters && bad_n > 0; it++) {
            if ((it & 2047) == 0 && now_sec() - t0 >= time_limit) break;
            total_steps++;
            double frac = (double)it / (double)cur_walk_iters;
            double p_noise = p_start + (p_end - p_start) * frac;

            int i = (rng_f64() < 0.95) ? bad_list[rng_int(bad_n)] : np_list[rng_int(n_np)];
            int nf = n_free[i];
            if (nf == 0) continue;

            int update_w = (!sym) && rng_int(2);
            uint32_t cur_row = update_w ? W[i] : U[i];
            uint32_t other_self = update_w ? U[i] : W[i];
            const uint32_t *target_mat = sym ? U : (update_w ? U : W);

            int nc = 0;
            if (one_hot) {
                for (int t = 0; t < nf; t++) cands[nc++] = 1u << free_cols[i][t];
            } else if (sym && n_valid_f2[i] > 0) {
                int nv = n_valid_f2[i];
                for (int t = 0; t < nv; t++) cands[nc++] = valid_f2[i][t];
            } else if (!sym && nf <= 6) {
                int lim = 1 << nf;
                for (int m = 1; m < lim; m++) {
                    uint32_t x = 0;
                    for (int t = 0; t < nf; t++) if ((m >> t) & 1) x |= (1u << free_cols[i][t]);
                    if (dot_f2(x, other_self)) cands[nc++] = x;
                }
            } else {
                /* Large n_free: 1-coord changes + 24 random 2-coord flips + 8 random 1-hot */
                for (int t = 0; t < nf && nc < 16; t++) {
                    uint32_t x = cur_row ^ (1u << free_cols[i][t]);
                    if (sym ? dot_f2(x, x) : dot_f2(x, other_self)) cands[nc++] = x;
                }
                for (int t = 0; t < 24 && nc < 40 && nf >= 2; t++) {
                    int a = rng_int(nf), b = rng_int(nf - 1);
                    if (b >= a) b++;
                    uint32_t x = cur_row ^ (1u << free_cols[i][a]) ^ (1u << free_cols[i][b]);
                    if (sym ? dot_f2(x, x) : dot_f2(x, other_self)) cands[nc++] = x;
                }
                for (int t = 0; t < 8 && nc < 48; t++) {
                    uint32_t x = 1u << free_cols[i][rng_int(nf)];
                    if (sym || dot_f2(x, other_self)) cands[nc++] = x;
                }
            }
            if (nc == 0) continue;

            uint32_t chosen;
            if (rng_f64() < p_noise) {
                chosen = cands[rng_int(nc)];
            } else {
                int best_ce = 1000000, ties = 0;
                chosen = cands[0];
                for (int t = 0; t < nc; t++) {
                    int ce = off_err_u_f2(i, cands[t], target_mat);
                    if (ce < best_ce) { best_ce = ce; chosen = cands[t]; ties = 1; }
                    else if (ce == best_ce) {
                        ties++;
                        if (rng_int(ties) == 0) chosen = cands[t];
                    }
                }
            }

            if (chosen == cur_row) continue;
            int old_e = off_err_u_f2(i, cur_row, target_mat);
            int new_e = off_err_u_f2(i, chosen, target_mat);
            if (sym) {
                U[i] = W[i] = chosen;
                cur_oe += 2 * (new_e - old_e);
            } else if (update_w) {
                W[i] = chosen;
                cur_oe += (new_e - old_e);
            } else {
                U[i] = chosen;
                cur_oe += (new_e - old_e);
            }

            bad_set(i, row_off_err_np_f2(i, U, W, sym));
            int zd = np_zdeg[i];
            for (int k = 0; k < zd; k++) {
                int j = np_zadj[i][k];
                bad_set(j, row_off_err_np_f2(j, U, W, sym));
            }

            if (bad_n == 0 || cur_oe < best_E) {
                int de2, oe2;
                int fe = eval_full_f2(U, W, &de2, &oe2);
                if (fe < best_E) {
                    best_E = fe; best_de = de2; best_oe = oe2;
                    memcpy(bestU, U, sizeof(U)); memcpy(bestW, W, sizeof(W));
                }
                if (fe == 0) break;
            }
        }
    }

    if (best_E == 0 && dump_path && dump_path[0] != '\0') {
        FILE *fo = fopen(dump_path, "w");
        if (fo) {
            fprintf(fo, "%d %d %d\n", g_p, g_n, g_r);
            for (int i = 0; i < g_n; i++)
                for (int k = 0; k < g_r; k++)
                    fprintf(fo, "%d%c", (bestU[i] >> k) & 1, k + 1 == g_r ? '\n' : ' ');
            for (int i = 0; i < g_n; i++)
                for (int k = 0; k < g_r; k++)
                    fprintf(fo, "%d%c", (bestW[i] >> k) & 1, k + 1 == g_r ? '\n' : ' ');
            fclose(fo);
        }
    }

    printf("{\"p\": 2, \"N\": %d, \"r\": %d, \"k_piv\": %d, \"best_E\": %d, \"best_diag_err\": %d, \"best_off_err\": %d, \"iters\": %d, \"restarts\": %d, \"sat\": %s}\n",
           g_n, g_r, g_k, best_E, best_de, best_oe, total_steps, restarts, best_E == 0 ? "true" : "false");
    return 0;
}

/* ==================== F_3 Hard-diag!=0 Row-Level WalkSAT ==================== */
static vec3_t valid_f3[MAX_N][MAX_ENUM_F3];
static int n_valid_f3[MAX_N];

static inline int off_err_u_f3(int i, vec3_t ui, const vec3_t *W) {
    int e = 0, zd = np_zdeg[i];
    for (int k = 0; k < zd; k++) {
        if (dot_f3(ui, W[np_zadj[i][k]]) != 0) e++;
    }
    return e;
}

static inline int row_off_err_np_f3(int i, const vec3_t *U, const vec3_t *W, int sym) {
    if (sym) return off_err_u_f3(i, U[i], W);
    int e = 0, zd = np_zdeg[i];
    vec3_t ui = U[i], wi = W[i];
    for (int k = 0; k < zd; k++) {
        int j = np_zadj[i][k];
        if (dot_f3(ui, W[j]) != 0) e++;
        if (dot_f3(U[j], wi) != 0) e++;
    }
    return e;
}

static void build_valid_sym_f3(uint32_t d2_mask) {
    for (int idx = 0; idx < n_np; idx++) {
        int i = np_list[idx];
        int nf = n_free[i];
        if (nf <= 6) {
            int lim = 1;
            for (int t = 0; t < nf; t++) lim *= 3;
            int nv = 0;
            for (int m = 1; m < lim && nv < MAX_ENUM_F3; m++) {
                int x = m;
                vec3_t v = {0, 0};
                int dg = 0;
                for (int t = 0; t < nf; t++) {
                    int dig = x % 3; x /= 3;
                    if (dig) {
                        int col = free_cols[i][t];
                        vec3_set(&v, col, dig);
                        dg += ((d2_mask >> col) & 1u) ? 2 : 1;
                    }
                }
                if (dg % 3 != 0) valid_f3[i][nv++] = v;
            }
            n_valid_f3[i] = nv;
        } else {
            n_valid_f3[i] = -1;
        }
    }
}

static vec3_t random_valid_row_f3(int i, vec3_t fixed_other, uint32_t d2_mask, int sym) {
    int nf = n_free[i];
    if (sym && n_valid_f3[i] > 0) return valid_f3[i][rng_int(n_valid_f3[i])];
    for (int tries = 0; tries < 64; tries++) {
        vec3_t v = {0, 0};
        for (int t = 0; t < nf; t++) {
            int dig = rng_int(3);
            if (dig) vec3_set(&v, free_cols[i][t], dig);
        }
        if (sym) {
            if (dot_f3(v, scale_d_f3(v, d2_mask)) != 0) return v;
        } else {
            if (dot_f3(v, fixed_other) != 0) return v;
        }
    }
    if (sym) {
        vec3_t v = {0, 0};
        vec3_set(&v, free_cols[i][rng_int(nf)], 1 + rng_int(2));
        return v;
    }
    for (int t = 0; t < nf; t++) {
        int col = free_cols[i][t];
        if (vec3_get(fixed_other, col) != 0) {
            vec3_t v = {0, 0};
            vec3_set(&v, col, 1 + rng_int(2));
            return v;
        }
    }
    vec3_t v = {0, 0};
    vec3_set(&v, free_cols[i][0], 1);
    return v;
}

static int run_f3(double time_limit, uint64_t seed, const char *dump_path) {
    rng_seed(seed);
    vec3_t U[MAX_N], W[MAX_N], bestU[MAX_N], bestW[MAX_N];
    int best_E = 1000000000, best_de = 1000000, best_oe = 1000000;
    int total_steps = 0, restarts = 0;
    double t0 = now_sec();

    int walk_iters = (g_n <= 60) ? 5000 : 12000;
    double p_start = 0.25, p_end = 0.15;

    while (now_sec() - t0 < time_limit && best_E > 0) {
        int use_warm = g_has_warm && (restarts < 3);
        int warm_idx = restarts;
        int mode = restarts % 5;
        restarts++;
        int one_hot = (!use_warm) && (mode == 4);
        int sym = use_warm ? g_warm_sym : (mode == 0 || mode == 1 || one_hot);
        int sparse_init = (mode == 0 || mode == 2 || one_hot);
        int cur_walk_iters = one_hot ? 15000 : walk_iters;
        uint32_t d2_mask = 0;
        if (sym && !one_hot) {
            if (use_warm) {
                d2_mask = g_warm_d2_mask;
            } else if (restarts > 1) {
                for (int c = g_k; c < g_r; c++) {
                    if (rng_int(2)) d2_mask |= (1u << c);
                }
            }
            build_valid_sym_f3(d2_mask);
        }

        for (int i = 0; i < g_n; i++) {
            if (is_piv[i]) {
                U[i].p = 1u << piv_col[i]; U[i].n = 0;
                W[i] = U[i];
            } else if (use_warm && i < g_warm_n && !(warm_idx > 0 && rng_int(10) == 0)) {
                U[i].p = g_warm_u3[i].p & free_mask[i]; U[i].n = g_warm_u3[i].n & free_mask[i];
                W[i].p = g_warm_w3[i].p & free_mask[i]; W[i].n = g_warm_w3[i].n & free_mask[i];
                if (dot_f3(U[i], W[i]) == 0) {
                    vec3_t z = {0, 0};
                    if (sym) { U[i] = random_valid_row_f3(i, z, d2_mask, 1); W[i] = scale_d_f3(U[i], d2_mask); }
                    else { U[i] = random_valid_row_f3(i, z, 0, 1); W[i] = random_valid_row_f3(i, U[i], 0, 0); }
                }
            } else if (n_free[i] == 0) {
                U[i].p = U[i].n = 0; W[i] = U[i];
            } else if (sparse_init && !use_warm) {
                U[i].p = U[i].n = 0;
                vec3_set(&U[i], free_cols[i][rng_int(n_free[i])], 1 + rng_int(2));
                W[i] = sym ? scale_d_f3(U[i], d2_mask) : U[i];
            } else if (sym) {
                vec3_t z = {0, 0};
                U[i] = random_valid_row_f3(i, z, d2_mask, 1);
                W[i] = scale_d_f3(U[i], d2_mask);
            } else {
                vec3_t z = {0, 0};
                U[i] = random_valid_row_f3(i, z, 0, 1);
                W[i] = random_valid_row_f3(i, U[i], 0, 0);
            }
        }

        bad_n = 0;
        for (int i = 0; i < g_n; i++) bad_pos[i] = -1;
        int cur_oe = 0;
        for (int idx = 0; idx < n_np; idx++) {
            int i = np_list[idx];
            bad_set(i, row_off_err_np_f3(i, U, W, sym));
            cur_oe += off_err_u_f3(i, U[i], W);
        }
        if (cur_oe < best_E) {
            int de2, oe2;
            int fe = eval_full_f3(U, W, &de2, &oe2);
            if (fe < best_E) {
                best_E = fe; best_de = de2; best_oe = oe2;
                memcpy(bestU, U, sizeof(U)); memcpy(bestW, W, sizeof(W));
            }
        }

        vec3_t cands[MAX_ENUM_F3];
        for (int it = 0; it < cur_walk_iters && bad_n > 0; it++) {
            if ((it & 2047) == 0 && now_sec() - t0 >= time_limit) break;
            total_steps++;
            double frac = (double)it / (double)cur_walk_iters;
            double p_noise = p_start + (p_end - p_start) * frac;

            int i = (rng_f64() < 0.95) ? bad_list[rng_int(bad_n)] : np_list[rng_int(n_np)];
            int nf = n_free[i];
            if (nf == 0) continue;

            int update_w = (!sym) && rng_int(2);
            vec3_t cur_row = update_w ? W[i] : U[i];
            vec3_t other_self = update_w ? U[i] : W[i];
            const vec3_t *target_mat = sym ? W : (update_w ? U : W);

            int nc = 0;
            if (one_hot) {
                for (int t = 0; t < nf; t++) {
                    vec3_t v = {0, 0};
                    vec3_set(&v, free_cols[i][t], 1);
                    cands[nc++] = v;
                }
            } else if (sym && n_valid_f3[i] > 0) {
                int nv = n_valid_f3[i];
                for (int t = 0; t < nv; t++) cands[nc++] = valid_f3[i][t];
            } else if (!sym && nf <= 4) {
                int lim = 1;
                for (int t = 0; t < nf; t++) lim *= 3;
                for (int m = 1; m < lim && nc < 64; m++) {
                    int x = m;
                    vec3_t v = {0, 0};
                    for (int t = 0; t < nf; t++) {
                        int dig = x % 3; x /= 3;
                        if (dig) vec3_set(&v, free_cols[i][t], dig);
                    }
                    if (dot_f3(v, other_self) != 0) cands[nc++] = v;
                }
            } else {
                /* 1-coord changes preserving diag != 0 */
                for (int t = 0; t < nf && nc < 16; t++) {
                    int col = free_cols[i][t];
                    int cv = vec3_get(cur_row, col);
                    for (int nv = 0; nv < 3 && nc < 16; nv++) {
                        if (nv == cv) continue;
                        vec3_t x = cur_row;
                        vec3_set(&x, col, nv);
                        int ok = sym ? (dot_f3(x, scale_d_f3(x, d2_mask)) != 0)
                                     : (dot_f3(x, other_self) != 0);
                        if (ok) cands[nc++] = x;
                    }
                }
                /* 24 random 2-coord flips preserving diag != 0 */
                for (int t = 0; t < 24 && nc < 40 && nf >= 2; t++) {
                    int a = rng_int(nf), b = rng_int(nf - 1);
                    if (b >= a) b++;
                    vec3_t x = cur_row;
                    int ca = free_cols[i][a], cb = free_cols[i][b];
                    vec3_set(&x, ca, (vec3_get(x, ca) + 1 + rng_int(2)) % 3);
                    vec3_set(&x, cb, (vec3_get(x, cb) + 1 + rng_int(2)) % 3);
                    int ok = sym ? (dot_f3(x, scale_d_f3(x, d2_mask)) != 0)
                                 : (dot_f3(x, other_self) != 0);
                    if (ok) cands[nc++] = x;
                }
                /* 8 random 1-hot sparse rows */
                for (int t = 0; t < 8 && nc < 48; t++) {
                    vec3_t x = {0, 0};
                    vec3_set(&x, free_cols[i][rng_int(nf)], 1 + rng_int(2));
                    int ok = sym || (dot_f3(x, other_self) != 0);
                    if (ok) cands[nc++] = x;
                }
            }
            if (nc == 0) continue;

            vec3_t chosen;
            if (rng_f64() < p_noise) {
                chosen = cands[rng_int(nc)];
            } else {
                int best_ce = 1000000, ties = 0;
                chosen = cands[0];
                for (int t = 0; t < nc; t++) {
                    int ce = off_err_u_f3(i, cands[t], target_mat);
                    if (ce < best_ce) { best_ce = ce; chosen = cands[t]; ties = 1; }
                    else if (ce == best_ce) {
                        ties++;
                        if (rng_int(ties) == 0) chosen = cands[t];
                    }
                }
            }

            if (chosen.p == cur_row.p && chosen.n == cur_row.n) continue;
            int old_e = off_err_u_f3(i, cur_row, target_mat);
            int new_e = off_err_u_f3(i, chosen, target_mat);
            if (sym) {
                U[i] = chosen;
                W[i] = scale_d_f3(chosen, d2_mask);
                cur_oe += 2 * (new_e - old_e);
            } else if (update_w) {
                W[i] = chosen;
                cur_oe += (new_e - old_e);
            } else {
                U[i] = chosen;
                cur_oe += (new_e - old_e);
            }

            bad_set(i, row_off_err_np_f3(i, U, W, sym));
            int zd = np_zdeg[i];
            for (int k = 0; k < zd; k++) {
                int j = np_zadj[i][k];
                bad_set(j, row_off_err_np_f3(j, U, W, sym));
            }

            if (bad_n == 0 || cur_oe < best_E) {
                int de2, oe2;
                int fe = eval_full_f3(U, W, &de2, &oe2);
                if (fe < best_E) {
                    best_E = fe; best_de = de2; best_oe = oe2;
                    memcpy(bestU, U, sizeof(U)); memcpy(bestW, W, sizeof(W));
                }
                if (fe == 0) break;
            }
        }
    }

    if (best_E == 0 && dump_path && dump_path[0] != '\0') {
        FILE *fo = fopen(dump_path, "w");
        if (fo) {
            fprintf(fo, "%d %d %d\n", g_p, g_n, g_r);
            for (int i = 0; i < g_n; i++)
                for (int k = 0; k < g_r; k++)
                    fprintf(fo, "%d%c", vec3_get(bestU[i], k), k + 1 == g_r ? '\n' : ' ');
            for (int i = 0; i < g_n; i++)
                for (int k = 0; k < g_r; k++)
                    fprintf(fo, "%d%c", vec3_get(bestW[i], k), k + 1 == g_r ? '\n' : ' ');
            fclose(fo);
        }
    }

    printf("{\"p\": 3, \"N\": %d, \"r\": %d, \"k_piv\": %d, \"best_E\": %d, \"best_diag_err\": %d, \"best_off_err\": %d, \"iters\": %d, \"restarts\": %d, \"sat\": %s}\n",
           g_n, g_r, g_k, best_E, best_de, best_oe, total_steps, restarts, best_E == 0 ? "true" : "false");
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "usage: %s <graph_file> <time_limit_s> <seed> [dump_file]\n", argv[0]);
        return 1;
    }
    const char *path = argv[1];
    double tl = atof(argv[2]);
    uint64_t seed = strtoull(argv[3], NULL, 10);
    const char *dump = (argc >= 5) ? argv[4] : "";
    const char *warm = (argc >= 6) ? argv[5] : "";

    FILE *fp = fopen(path, "r");
    if (!fp) { perror("fopen graph"); return 1; }
    if (fscanf(fp, "%d %d %d", &g_p, &g_n, &g_r) != 3) { fclose(fp); return 1; }
    if ((g_p != 2 && g_p != 3) || g_n <= 0 || g_n > MAX_N || g_r <= 0 || g_r > MAX_R) {
        fprintf(stderr, "unsupported params p=%d N=%d r=%d\n", g_p, g_n, g_r);
        fclose(fp); return 1;
    }

    memset(is_piv, 0, sizeof(is_piv));
    for (int i = 0; i < g_n; i++) piv_col[i] = -1;
    if (fscanf(fp, "%d", &g_k) != 1 || g_k < 0 || g_k > g_r) {
        fprintf(stderr, "bad k_piv\n");
        fclose(fp); return 1;
    }
    for (int c = 0; c < g_k; c++) {
        int v = -1;
        if (fscanf(fp, "%d", &v) != 1 || v < 0 || v >= g_n || is_piv[v]) {
            fprintf(stderr, "bad piv vert\n");
            fclose(fp); return 1;
        }
        piv_verts[c] = v;
        is_piv[v] = 1;
        piv_col[v] = c;
    }

    uint32_t mask_all = (g_r == 32) ? 0xFFFFFFFFu : ((1u << g_r) - 1u);
    for (int i = 0; i < g_n; i++) free_mask[i] = mask_all;

    for (int i = 0; i < g_n; i++) {
        if (fscanf(fp, "%d", &zdeg[i]) != 1 || zdeg[i] < 0 || zdeg[i] > MAX_ZDEG) {
            fprintf(stderr, "bad zdeg at %d\n", i);
            fclose(fp); return 1;
        }
        np_zdeg[i] = 0;
        for (int k = 0; k < zdeg[i]; k++) {
            int j = -1;
            if (fscanf(fp, "%d", &j) != 1 || j < 0 || j >= g_n) { fclose(fp); return 1; }
            zadj[i][k] = j;
            if (!is_piv[i] && is_piv[j]) {
                free_mask[i] &= ~(1u << piv_col[j]);
            } else if (!is_piv[i] && !is_piv[j]) {
                np_zadj[i][np_zdeg[i]++] = j;
            }
        }
    }
    fclose(fp);

    n_np = 0;
    for (int i = 0; i < g_n; i++) {
        if (!is_piv[i]) {
            np_list[n_np++] = i;
            n_free[i] = 0;
            for (int c = 0; c < g_r; c++) {
                if ((free_mask[i] >> c) & 1u) free_cols[i][n_free[i]++] = c;
            }
        } else {
            free_mask[i] = (1u << piv_col[i]);
            n_free[i] = 0;
        }
    }

    if (warm[0] != '\0') load_warm_dump(warm);

    if (g_p == 2) return run_f2(tl, seed, dump);
    return run_f3(tl, seed, dump);
}
