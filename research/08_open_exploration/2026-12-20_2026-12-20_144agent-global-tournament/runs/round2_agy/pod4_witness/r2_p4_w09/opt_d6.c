// Fast exact d=6 C_7^{box 6} independent-set flatness & anti-Bohr optimizer
// Exact conflict tracking (uint8 conf[N], B_1 = {-1,0,1}^6 has 729 cells)
// Exact E_add (L4) tracking via r_diff[N]
// Exact b=1 Parseval share tracking via K_b1[N] convolution kernel
// Exact full 6D radix-7 FFT + top-K conjugate-pair watchlist for max|xhat|/M
//
// Compile: clang -O3 -pthread opt_d6.c -lm -o opt_d6

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <pthread.h>

#define D 6
#define Q 7
#define N 117649   // 7^6
#define MAX_M 1400
#define WATCH_K 256
#define MAX_FREE 8192

static const int POW7[D] = {16807, 2401, 343, 49, 7, 1};
static const uint8_t SUB7[15] = {0,1,2,3,4,5,6,0,1,2,3,4,5,6,0}; // index 7 + a - b
static const uint8_t ADD7[14] = {0,1,2,3,4,5,6,0,1,2,3,4,5,6};
static const uint8_t IS_B[7] = {0,0,0,1,1,0,0};

// Global read-only tables
static uint8_t COORD[N][D];
static int NEG_IDX[N];
static uint8_t B_VAL[N];
static double K_B1[N];
static double COS7[7], SIN7[7];
static double W_RE[7][7], W_IM[7][7];
static double TW_INV[7];

static void init_tables(void) {
    for (int i = 0; i < 7; i++) {
        double ang = -2.0 * M_PI * i / 7.0;
        COS7[i] = cos(ang);
        SIN7[i] = sin(ang);
        for (int j = 0; j < 7; j++) {
            double a = -2.0 * M_PI * ((i * j) % 7) / 7.0;
            W_RE[i][j] = cos(a);
            W_IM[i][j] = sin(a);
        }
    }
    double f0[7], f1[7];
    for (int a = 0; a < 7; a++) {
        double s0 = 0.0, s1 = 0.0;
        for (int c = 0; c < 7; c++) {
            double cv = cos(2.0 * M_PI * c * a / 7.0);
            if (IS_B[c]) s1 += cv;
            else s0 += cv;
        }
        f0[a] = s0 / 7.0;
        f1[a] = s1 / 7.0;
    }
    for (int idx = 0; idx < N; idx++) {
        int t = idx;
        int neg = 0;
        int b = 0;
        for (int j = D - 1; j >= 0; j--) {
            int c = t % 7;
            t /= 7;
            COORD[idx][j] = (uint8_t)c;
            int nc = (c == 0) ? 0 : (7 - c);
            neg += nc * POW7[j];
            b += IS_B[c];
        }
        NEG_IDX[idx] = neg;
        B_VAL[idx] = (uint8_t)b;
        // K_b1(w) = sum_j f1(w_j) * prod_{k != j} f0(w_k)
        double kb = 0.0;
        for (int j = 0; j < D; j++) {
            double p = f1[COORD[idx][j]];
            for (int k = 0; k < D; k++) {
                if (k != j) p *= f0[COORD[idx][k]];
            }
            kb += p;
        }
        K_B1[idx] = kb;
    }
}

static inline int diff_idx(int u, int v) {
    int d0 = SUB7[7 + COORD[u][0] - COORD[v][0]];
    int d1 = SUB7[7 + COORD[u][1] - COORD[v][1]];
    int d2 = SUB7[7 + COORD[u][2] - COORD[v][2]];
    int d3 = SUB7[7 + COORD[u][3] - COORD[v][3]];
    int d4 = SUB7[7 + COORD[u][4] - COORD[v][4]];
    int d5 = SUB7[7 + COORD[u][5] - COORD[v][5]];
    return d0*16807 + d1*2401 + d2*343 + d3*49 + d4*7 + d5;
}

static void fft6d(double *re, double *im) {
    double tr[7], ti[7], yr[7], yi[7];
    for (int axis = 0; axis < D; axis++) {
        int stride = POW7[axis];
        int step = stride * 7;
        for (int base = 0; base < N; base += step) {
            for (int off = 0; off < stride; off++) {
                int p = base + off;
                for (int k = 0; k < 7; k++) {
                    tr[k] = re[p + k * stride];
                    ti[k] = im[p + k * stride];
                }
                // DC
                yr[0] = tr[0]+tr[1]+tr[2]+tr[3]+tr[4]+tr[5]+tr[6];
                yi[0] = ti[0]+ti[1]+ti[2]+ti[3]+ti[4]+ti[5]+ti[6];
                for (int m = 1; m < 7; m++) {
                    double sr = tr[0], si = ti[0];
                    for (int k = 1; k < 7; k++) {
                        double wr = W_RE[m][k], wi = W_IM[m][k];
                        sr += tr[k]*wr - ti[k]*wi;
                        si += tr[k]*wi + ti[k]*wr;
                    }
                    yr[m] = sr;
                    yi[m] = si;
                }
                for (int m = 0; m < 7; m++) {
                    re[p + m * stride] = yr[m];
                    im[p + m * stride] = yi[m];
                }
            }
        }
    }
}

typedef struct {
    uint64_t s;
} RNG;

static inline uint64_t rng_next(RNG *r) {
    uint64_t x = r->s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    r->s = x;
    return x * 2685821657736338717ULL;
}
static inline double rng_dbl(RNG *r) {
    return (rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}
static inline int rng_int(RNG *r, int n) {
    return (int)(rng_next(r) % (uint64_t)n);
}

typedef struct {
    int M;
    int sel[MAX_M];
    int pos_in_sel[N];
    uint8_t sel_c[MAX_M][D];

    uint8_t conf[N];
    int free_list[MAX_FREE];
    int free_pos[N];
    int free_n;

    uint16_t r_diff[N];
    int64_t E_add;
    double S_b1;

    // Watchlist (top WATCH_K conjugate-pair modes)
    int w_n;
    uint8_t w_chi[WATCH_K][D];
    double w_re[WATCH_K], w_im[WATCH_K];

    // FFT scratch
    double *fft_re, *fft_im;
    double true_max, true_l4, true_b1, true_beta0;
} State;

static void state_init(State *st) {
    memset(st->pos_in_sel, -1, sizeof(st->pos_in_sel));
    memset(st->conf, 0, sizeof(st->conf));
    memset(st->free_pos, -1, sizeof(st->free_pos));
    memset(st->r_diff, 0, sizeof(st->r_diff));
    st->M = 0;
    st->free_n = 0;
    st->E_add = 0;
    st->S_b1 = 0.0;
    st->w_n = 0;
    st->fft_re = (double *)malloc(sizeof(double) * N);
    st->fft_im = (double *)malloc(sizeof(double) * N);
}

static void state_free(State *st) {
    free(st->fft_re);
    free(st->fft_im);
}

static inline void free_add(State *st, int v) {
    if (st->free_pos[v] >= 0) return;
    if (st->free_n < MAX_FREE) {
        st->free_pos[v] = st->free_n;
        st->free_list[st->free_n++] = v;
    }
}
static inline void free_del(State *st, int v) {
    int p = st->free_pos[v];
    if (p < 0) return;
    int last = st->free_list[--st->free_n];
    st->free_list[p] = last;
    st->free_pos[last] = p;
    st->free_pos[v] = -1;
}

static void add_vertex(State *st, int v, int update_fourier) {
    // Update conflicts in B_1(v)
    int c0[3], c1[3], c2[3], c3[3], c4[3], c5[3];
    for (int k = 0; k < 3; k++) {
        int off = (k == 0) ? 6 : (k - 1);
        c0[k] = ADD7[COORD[v][0] + off] * 16807;
        c1[k] = ADD7[COORD[v][1] + off] * 2401;
        c2[k] = ADD7[COORD[v][2] + off] * 343;
        c3[k] = ADD7[COORD[v][3] + off] * 49;
        c4[k] = ADD7[COORD[v][4] + off] * 7;
        c5[k] = ADD7[COORD[v][5] + off];
    }
    for (int i0 = 0; i0 < 3; i0++) { int b0 = c0[i0];
    for (int i1 = 0; i1 < 3; i1++) { int b1 = b0 + c1[i1];
    for (int i2 = 0; i2 < 3; i2++) { int b2 = b1 + c2[i2];
    for (int i3 = 0; i3 < 3; i3++) { int b3 = b2 + c3[i3];
    for (int i4 = 0; i4 < 3; i4++) { int b4 = b3 + c4[i4];
    for (int i5 = 0; i5 < 3; i5++) {
        int nb = b4 + c5[i5];
        if (st->conf[nb]++ == 0 && st->free_pos[nb] >= 0) {
            free_del(st, nb);
        }
    }}}}}}

    int m = st->M;
    if (update_fourier) {
        // r_diff[0] goes from m to m+1
        st->E_add += 2 * (int64_t)st->r_diff[0] + 1;
        st->r_diff[0]++;
        double sb = K_B1[0];
        uint8_t v0 = COORD[v][0], v1 = COORD[v][1], v2 = COORD[v][2];
        uint8_t v3 = COORD[v][3], v4 = COORD[v][4], v5 = COORD[v][5];
        for (int i = 0; i < m; i++) {
            int d = SUB7[7 + v0 - st->sel_c[i][0]] * 16807
                  + SUB7[7 + v1 - st->sel_c[i][1]] * 2401
                  + SUB7[7 + v2 - st->sel_c[i][2]] * 343
                  + SUB7[7 + v3 - st->sel_c[i][3]] * 49
                  + SUB7[7 + v4 - st->sel_c[i][4]] * 7
                  + SUB7[7 + v5 - st->sel_c[i][5]];
            int nd = NEG_IDX[d];
            st->E_add += 2 * (int64_t)st->r_diff[d] + 1;
            st->r_diff[d]++;
            st->E_add += 2 * (int64_t)st->r_diff[nd] + 1;
            st->r_diff[nd]++;
            sb += 2.0 * K_B1[d];
        }
        st->S_b1 += sb;
        for (int k = 0; k < st->w_n; k++) {
            int dot = (st->w_chi[k][0]*v0 + st->w_chi[k][1]*v1 + st->w_chi[k][2]*v2
                     + st->w_chi[k][3]*v3 + st->w_chi[k][4]*v4 + st->w_chi[k][5]*v5) % 7;
            st->w_re[k] += COS7[dot];
            st->w_im[k] += SIN7[dot];
        }
    }

    st->sel[m] = v;
    st->pos_in_sel[v] = m;
    for (int j = 0; j < D; j++) st->sel_c[m][j] = COORD[v][j];
    st->M = m + 1;
}

static void rem_vertex(State *st, int pos, int update_fourier) {
    int v = st->sel[pos];
    int last_pos = --st->M;
    int last_v = st->sel[last_pos];
    st->sel[pos] = last_v;
    st->pos_in_sel[last_v] = pos;
    st->pos_in_sel[v] = -1;
    for (int j = 0; j < D; j++) st->sel_c[pos][j] = st->sel_c[last_pos][j];

    if (update_fourier) {
        int m = st->M;
        st->E_add += -2 * (int64_t)st->r_diff[0] + 1;
        st->r_diff[0]--;
        double sb = K_B1[0];
        uint8_t v0 = COORD[v][0], v1 = COORD[v][1], v2 = COORD[v][2];
        uint8_t v3 = COORD[v][3], v4 = COORD[v][4], v5 = COORD[v][5];
        for (int i = 0; i < m; i++) {
            int d = SUB7[7 + v0 - st->sel_c[i][0]] * 16807
                  + SUB7[7 + v1 - st->sel_c[i][1]] * 2401
                  + SUB7[7 + v2 - st->sel_c[i][2]] * 343
                  + SUB7[7 + v3 - st->sel_c[i][3]] * 49
                  + SUB7[7 + v4 - st->sel_c[i][4]] * 7
                  + SUB7[7 + v5 - st->sel_c[i][5]];
            int nd = NEG_IDX[d];
            st->E_add += -2 * (int64_t)st->r_diff[d] + 1;
            st->r_diff[d]--;
            st->E_add += -2 * (int64_t)st->r_diff[nd] + 1;
            st->r_diff[nd]--;
            sb += 2.0 * K_B1[d];
        }
        st->S_b1 -= sb;
        for (int k = 0; k < st->w_n; k++) {
            int dot = (st->w_chi[k][0]*v0 + st->w_chi[k][1]*v1 + st->w_chi[k][2]*v2
                     + st->w_chi[k][3]*v3 + st->w_chi[k][4]*v4 + st->w_chi[k][5]*v5) % 7;
            st->w_re[k] -= COS7[dot];
            st->w_im[k] -= SIN7[dot];
        }
    }

    int c0[3], c1[3], c2[3], c3[3], c4[3], c5[3];
    for (int k = 0; k < 3; k++) {
        int off = (k == 0) ? 6 : (k - 1);
        c0[k] = ADD7[COORD[v][0] + off] * 16807;
        c1[k] = ADD7[COORD[v][1] + off] * 2401;
        c2[k] = ADD7[COORD[v][2] + off] * 343;
        c3[k] = ADD7[COORD[v][3] + off] * 49;
        c4[k] = ADD7[COORD[v][4] + off] * 7;
        c5[k] = ADD7[COORD[v][5] + off];
    }
    for (int i0 = 0; i0 < 3; i0++) { int b0 = c0[i0];
    for (int i1 = 0; i1 < 3; i1++) { int b1 = b0 + c1[i1];
    for (int i2 = 0; i2 < 3; i2++) { int b2 = b1 + c2[i2];
    for (int i3 = 0; i3 < 3; i3++) { int b3 = b2 + c3[i3];
    for (int i4 = 0; i4 < 3; i4++) { int b4 = b3 + c4[i4];
    for (int i5 = 0; i5 < 3; i5++) {
        int nb = b4 + c5[i5];
        if (--st->conf[nb] == 0) {
            free_add(st, nb);
        }
    }}}}}}
}

static void rebuild_free_list(State *st) {
    memset(st->free_pos, -1, sizeof(st->free_pos));
    st->free_n = 0;
    for (int v = 0; v < N; v++) {
        if (st->conf[v] == 0) free_add(st, v);
    }
}

static void rebuild_fourier_from_scratch(State *st) {
    memset(st->r_diff, 0, sizeof(st->r_diff));
    st->E_add = 0;
    st->S_b1 = 0.0;
    int m = st->M;
    st->r_diff[0] = (uint16_t)m;
    double sb = m * K_B1[0];
    for (int i = 0; i < m; i++) {
        int u = st->sel[i];
        for (int j = i + 1; j < m; j++) {
            int v = st->sel[j];
            int d = diff_idx(u, v);
            st->r_diff[d]++;
            st->r_diff[NEG_IDX[d]]++;
            sb += 2.0 * K_B1[d];
        }
    }
    int64_t ea = 0;
    for (int w = 0; w < N; w++) {
        int64_t r = st->r_diff[w];
        ea += r * r;
    }
    st->E_add = ea;
    st->S_b1 = sb;
}

typedef struct {
    int idx;
    double p2;
} ModeItem;

static int cmp_mode_desc(const void *a, const void *b) {
    double da = ((const ModeItem *)a)->p2;
    double db = ((const ModeItem *)b)->p2;
    return (db > da) - (db < da);
}

static void refresh_fft_and_watchlist(State *st) {
    memset(st->fft_re, 0, sizeof(double) * N);
    memset(st->fft_im, 0, sizeof(double) * N);
    for (int i = 0; i < st->M; i++) {
        st->fft_re[st->sel[i]] = 1.0;
    }
    fft6d(st->fft_re, st->fft_im);

    double M = (double)st->M;
    double M2 = M * M;
    double M4 = M2 * M2;
    double sum_p4 = 0.0;
    double sum_b1 = 0.0;
    double sum_b0 = 0.0;
    double max_p2 = 0.0;
    double tot_ndc = (double)N * M - M2;

    // Collect top modes via threshold / partial sort
    ModeItem top[WATCH_K];
    int tn = 0;
    double min_top = 0.0;
    int min_pos = 0;

    for (int idx = 1; idx < N; idx++) {
        double rr = st->fft_re[idx], ii = st->fft_im[idx];
        double p2 = rr * rr + ii * ii;
        sum_p4 += p2 * p2;
        if (B_VAL[idx] == 1) sum_b1 += p2;
        else if (B_VAL[idx] == 0) sum_b0 += p2;
        if (p2 > max_p2) max_p2 = p2;

        // Keep canonical half of conjugate pairs: idx < NEG_IDX[idx]
        if (idx < NEG_IDX[idx]) {
            if (tn < WATCH_K) {
                top[tn].idx = idx;
                top[tn].p2 = p2;
                if (tn == 0 || p2 < min_top) { min_top = p2; min_pos = tn; }
                tn++;
            } else if (p2 > min_top) {
                top[min_pos].idx = idx;
                top[min_pos].p2 = p2;
                min_top = top[0].p2;
                min_pos = 0;
                for (int k = 1; k < WATCH_K; k++) {
                    if (top[k].p2 < min_top) { min_top = top[k].p2; min_pos = k; }
                }
            }
        }
    }
    qsort(top, (size_t)tn, sizeof(ModeItem), cmp_mode_desc);
    st->w_n = tn;
    for (int k = 0; k < tn; k++) {
        int idx = top[k].idx;
        for (int j = 0; j < D; j++) st->w_chi[k][j] = COORD[idx][j];
        st->w_re[k] = st->fft_re[idx];
        st->w_im[k] = st->fft_im[idx];
    }

    st->true_max = sqrt(max_p2) / M;
    st->true_l4 = sum_p4 / M4;
    st->true_b1 = sum_b1 / tot_ndc;
    st->true_beta0 = sum_b0 / tot_ndc;
}

static inline double watch_max_and_soft(const State *st, double *out_soft) {
    double M = (double)st->M;
    double invM = 1.0 / M;
    double mx = 0.0;
    double s8 = 0.0;
    for (int k = 0; k < st->w_n; k++) {
        double p2 = (st->w_re[k]*st->w_re[k] + st->w_im[k]*st->w_im[k]) * invM * invM;
        if (p2 > mx) mx = p2;
        double p4 = p2 * p2;
        s8 += p4 * p4;
    }
    if (out_soft) *out_soft = pow(s8, 0.125);
    return sqrt(mx);
}

static inline double current_energy(const State *st, double w_max, double w_soft, double w_l4, double w_b1) {
    double M = (double)st->M;
    double l4 = ((double)N * (double)st->E_add) / (M * M * M * M) - 1.0;
    double b1 = ((double)N * st->S_b1) / (M * ((double)N - M));
    double mx = 0.0, sf = 0.0;
    if (w_max != 0.0 || w_soft != 0.0) {
        mx = watch_max_and_soft(st, &sf);
    }
    return w_max * mx + w_soft * sf + w_l4 * l4 + w_b1 * b1;
}

static int load_witness(const char *path, int *out_pts) {
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    char line[256];
    int m = 0;
    while (fgets(line, sizeof(line), f)) {
        char *p = line;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0' || *p == '\n' || *p == '#') continue;
        int c[D];
        if (sscanf(p, "%d %d %d %d %d %d", &c[0], &c[1], &c[2], &c[3], &c[4], &c[5]) == D) {
            int idx = 0;
            for (int j = 0; j < D; j++) idx = idx * 7 + c[j];
            out_pts[m++] = idx;
        }
    }
    fclose(f);
    return m;
}

static void save_witness(const char *path, const int *pts, int M, const char *comment) {
    FILE *f = fopen(path, "w");
    if (!f) { fprintf(stderr, "Cannot write %s\n", path); return; }
    if (comment) fprintf(f, "# %s\n", comment);
    for (int i = 0; i < M; i++) {
        int idx = pts[i];
        fprintf(f, "%d %d %d %d %d %d\n",
                COORD[idx][0], COORD[idx][1], COORD[idx][2],
                COORD[idx][3], COORD[idx][4], COORD[idx][5]);
    }
    fclose(f);
}

static int verify_exact(const int *pts, int M) {
    for (int i = 0; i < M; i++) {
        for (int j = i + 1; j < M; j++) {
            int u = pts[i], v = pts[j];
            if (u == v) return 1;
            int mx = 0;
            for (int k = 0; k < D; k++) {
                int df = abs((int)COORD[u][k] - (int)COORD[v][k]);
                if (df > 3) df = 7 - df;
                if (df > mx) mx = df;
            }
            if (mx <= 1) return 2;
        }
    }
    return 0;
}

static void load_into_state(State *st, const int *pts, int M) {
    memset(st->pos_in_sel, -1, sizeof(st->pos_in_sel));
    memset(st->conf, 0, sizeof(st->conf));
    memset(st->free_pos, -1, sizeof(st->free_pos));
    st->M = 0;
    st->free_n = 0;
    for (int i = 0; i < M; i++) add_vertex(st, pts[i], 0);
    rebuild_free_list(st);
    rebuild_fourier_from_scratch(st);
    refresh_fft_and_watchlist(st);
}

typedef struct {
    int tid;
    const char *mode; // "flat" or "lift"
    int target_M;
    double w_max, w_soft, w_l4, w_b1;
    double t_start, t_end;
    double seconds;
    uint64_t seed;
    int init_M;
    const int *init_pts;
    int save_obj; // 0=max, 1=l4, 2=b1, 3=joint, 4=lift
    char out_path[512];

    // Results
    int best_M;
    double best_max, best_l4, best_b1, best_beta0, best_score;
    int best_pts[MAX_M];
    long iters, accepts, refreshes, kicks, upgrades;
} Task;

static double score_true(const State *st, int save_obj) {
    if (save_obj == 0) return st->true_max;
    if (save_obj == 1) return st->true_l4;
    if (save_obj == 2) return st->true_b1;
    if (save_obj == 3) return st->true_max + 0.15 * st->true_l4 + 2.0 * st->true_b1;
    return -st->M;
}

static void *worker(void *arg) {
    Task *tk = (Task *)arg;
    RNG rng = {tk->seed ^ 0x9e3779b97f4a7c15ULL};
    State *st = (State *)malloc(sizeof(State));
    state_init(st);
    load_into_state(st, tk->init_pts, tk->init_M);

    // If target_M < init_M, greedily drop highest-objective vertices down to target_M
    while (st->M > tk->target_M) {
        int best_p = 0;
        double best_e = 1e30;
        int trials = (st->M < 40) ? st->M : 40;
        for (int tr = 0; tr < trials; tr++) {
            int p = rng_int(&rng, st->M);
            int u = st->sel[p];
            rem_vertex(st, p, 1);
            double e = current_energy(st, tk->w_max, tk->w_soft, tk->w_l4, tk->w_b1);
            add_vertex(st, u, 1);
            if (e < best_e) { best_e = e; best_p = p; }
        }
        rem_vertex(st, best_p, 1);
    }
    if (st->M != tk->init_M) {
        refresh_fft_and_watchlist(st);
    }

    tk->best_M = st->M;
    tk->best_max = st->true_max;
    tk->best_l4 = st->true_l4;
    tk->best_b1 = st->true_b1;
    tk->best_beta0 = st->true_beta0;
    tk->best_score = score_true(st, tk->save_obj);
    memcpy(tk->best_pts, st->sel, sizeof(int) * st->M);

    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);

    long it = 0, acc = 0, ref = 0, kicks = 0, upg = 0;
    int since_ref = 0;
    double cur_e = current_energy(st, tk->w_max, tk->w_soft, tk->w_l4, tk->w_b1);
    int is_lift = (strcmp(tk->mode, "lift") == 0);

    // Keep a working backup for ruin-recreate kicks in lift mode
    int bk_pts[MAX_M];
    int bk_M = st->M;
    memcpy(bk_pts, st->sel, sizeof(int) * st->M);

    while (1) {
        if ((it & 2047) == 0) {
            clock_gettime(CLOCK_MONOTONIC, &ts1);
            double elapsed = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);
            if (elapsed >= tk->seconds) break;
            if (is_lift && (it % 65536 == 0) && it > 0) {
                // Ruin-and-recreate kick from best_pts
                int k = 8 + rng_int(&rng, 40);
                load_into_state(st, tk->best_pts, tk->best_M);
                for (int r = 0; r < k && st->M > 0; r++) {
                    rem_vertex(st, rng_int(&rng, st->M), 0);
                }
                while (st->free_n > 0) {
                    int fi = rng_int(&rng, st->free_n);
                    add_vertex(st, st->free_list[fi], 0);
                }
                kicks++;
            }
        }
        it++;

        if (is_lift) {
            // Try adding any free vertex immediately
            while (st->free_n > 0) {
                int fi = rng_int(&rng, st->free_n);
                add_vertex(st, st->free_list[fi], 0);
                if (st->M > tk->best_M) {
                    tk->best_M = st->M;
                    memcpy(tk->best_pts, st->sel, sizeof(int) * st->M);
                    upg++;
                }
            }
            // Pick random vertex u, remove it; if free_n >= 2, add up to 2!
            int p = rng_int(&rng, st->M);
            int u = st->sel[p];
            rem_vertex(st, p, 0);
            if (st->free_n >= 2) {
                // Try adding two non-adjacent free vertices (sample several pairs)
                int added = 0;
                if (st->free_n == 2) {
                    int a = st->free_list[0], b = st->free_list[1];
                    int mx = 0;
                    for (int j = 0; j < D; j++) {
                        int df = abs((int)COORD[a][j] - (int)COORD[b][j]);
                        if (df > 3) df = 7 - df;
                        if (df > mx) mx = df;
                    }
                    if (mx >= 2) {
                        add_vertex(st, a, 0);
                        add_vertex(st, b, 0);
                        added = 2;
                    }
                } else {
                    int tries = (st->free_n < 12) ? (st->free_n * st->free_n) : 40;
                    for (int tr = 0; tr < tries; tr++) {
                        int i1 = rng_int(&rng, st->free_n);
                        int i2 = rng_int(&rng, st->free_n);
                        if (i1 == i2) continue;
                        int a = st->free_list[i1], b = st->free_list[i2];
                        int mx = 0;
                        for (int j = 0; j < D; j++) {
                            int df = abs((int)COORD[a][j] - (int)COORD[b][j]);
                            if (df > 3) df = 7 - df;
                            if (df > mx) mx = df;
                        }
                        if (mx >= 2) {
                            add_vertex(st, a, 0);
                            add_vertex(st, b, 0);
                            added = 2;
                            break;
                        }
                    }
                }
                if (added == 2) {
                    // Greedily add any more free
                    while (st->free_n > 0) add_vertex(st, st->free_list[rng_int(&rng, st->free_n)], 0);
                    acc++;
                    if (st->M > tk->best_M) {
                        tk->best_M = st->M;
                        memcpy(tk->best_pts, st->sel, sizeof(int) * st->M);
                        upg++;
                    }
                    continue;
                }
                // Else do a random swap into one of the free vertices
                int nv = st->free_list[rng_int(&rng, st->free_n)];
                add_vertex(st, nv, 0);
                acc++;
            } else {
                // Only u itself is free — put it back
                add_vertex(st, u, 0);
            }
            continue;
        }

        // FLATNESS / ANTI-BOHR MODE
        // Compute current temperature
        double progress = (double)(it % 400000) / 400000.0;
        double temp = tk->t_start * pow(tk->t_end / tk->t_start, progress);

        // Occasionally do a small ruin-and-recreate kick (keeping M fixed if possible)
        if ((it % 25000 == 0) && tk->tid >= 4) {
            int save_M = st->M;
            int save_pts[MAX_M];
            memcpy(save_pts, st->sel, sizeof(int) * save_M);
            int k = 3 + rng_int(&rng, 5);
            for (int r = 0; r < k; r++) {
                rem_vertex(st, rng_int(&rng, st->M), 1);
            }
            int guard = 0;
            while (st->M < save_M && st->free_n > 0 && guard < 20) {
                int fi = rng_int(&rng, st->free_n);
                add_vertex(st, st->free_list[fi], 1);
                guard++;
            }
            if (st->M == save_M) {
                double ne = current_energy(st, tk->w_max, tk->w_soft, tk->w_l4, tk->w_b1);
                if (ne <= cur_e + 0.05) {
                    cur_e = ne;
                    kicks++;
                    since_ref += k;
                    if (since_ref >= 40) {
                        refresh_fft_and_watchlist(st);
                        ref++;
                        since_ref = 0;
                        double sc = score_true(st, tk->save_obj);
                        if (sc < tk->best_score) {
                            tk->best_score = sc;
                            tk->best_M = st->M;
                            tk->best_max = st->true_max;
                            tk->best_l4 = st->true_l4;
                            tk->best_b1 = st->true_b1;
                            tk->best_beta0 = st->true_beta0;
                            memcpy(tk->best_pts, st->sel, sizeof(int) * st->M);
                        }
                        cur_e = current_energy(st, tk->w_max, tk->w_soft, tk->w_l4, tk->w_b1);
                    }
                    continue;
                }
            }
            // Rollback
            load_into_state(st, save_pts, save_M);
            cur_e = current_energy(st, tk->w_max, tk->w_soft, tk->w_l4, tk->w_b1);
            continue;
        }

        // Standard 1-1 swap (or check 1-2 upgrade!)
        int p = rng_int(&rng, st->M);
        int u = st->sel[p];
        rem_vertex(st, p, 1);

        if (st->free_n <= 1) {
            add_vertex(st, u, 1);
            continue;
        }

        // Pick a free vertex != u
        int fi = rng_int(&rng, st->free_n);
        int nv = st->free_list[fi];
        if (nv == u) {
            fi = (fi + 1) % st->free_n;
            nv = st->free_list[fi];
        }
        add_vertex(st, nv, 1);

        // Opportunistic M+1 upgrade!
        if (st->free_n > 0) {
            int extra = st->free_list[rng_int(&rng, st->free_n)];
            add_vertex(st, extra, 1);
            upg++;
            if (st->M > tk->target_M) {
                // Keep upgrading!
                while (st->free_n > 0) add_vertex(st, st->free_list[rng_int(&rng, st->free_n)], 1);
                refresh_fft_and_watchlist(st);
                printf("[UPGRADE T%d!] Reached M=%d (max=%.6f L4=%.6f b1=%.6f)\n",
                       tk->tid, st->M, st->true_max, st->true_l4, st->true_b1);
                fflush(stdout);
                tk->best_M = st->M;
                tk->best_max = st->true_max;
                tk->best_l4 = st->true_l4;
                tk->best_b1 = st->true_b1;
                tk->best_beta0 = st->true_beta0;
                tk->best_score = -1e9;
                memcpy(tk->best_pts, st->sel, sizeof(int) * st->M);
                tk->target_M = st->M;
                cur_e = current_energy(st, tk->w_max, tk->w_soft, tk->w_l4, tk->w_b1);
                continue;
            }
        }

        double new_e = current_energy(st, tk->w_max, tk->w_soft, tk->w_l4, tk->w_b1);
        double delta = new_e - cur_e;
        if (delta <= 0.0 || rng_dbl(&rng) < exp(-delta / temp)) {
            cur_e = new_e;
            acc++;
            since_ref++;
            if (since_ref >= 50) {
                refresh_fft_and_watchlist(st);
                ref++;
                since_ref = 0;
                double sc = score_true(st, tk->save_obj);
                if (st->M > tk->best_M || (st->M == tk->best_M && sc < tk->best_score)) {
                    tk->best_score = sc;
                    tk->best_M = st->M;
                    tk->best_max = st->true_max;
                    tk->best_l4 = st->true_l4;
                    tk->best_b1 = st->true_b1;
                    tk->best_beta0 = st->true_beta0;
                    memcpy(tk->best_pts, st->sel, sizeof(int) * st->M);
                }
                cur_e = current_energy(st, tk->w_max, tk->w_soft, tk->w_l4, tk->w_b1);
            }
        } else {
            // Undo swap (nv is at st->M - 1)
            rem_vertex(st, st->M - 1, 1);
            add_vertex(st, u, 1);
        }
    }

    // Final exact check
    refresh_fft_and_watchlist(st);
    double sc = score_true(st, tk->save_obj);
    if (st->M > tk->best_M || (st->M == tk->best_M && sc < tk->best_score)) {
        tk->best_score = sc;
        tk->best_M = st->M;
        tk->best_max = st->true_max;
        tk->best_l4 = st->true_l4;
        tk->best_b1 = st->true_b1;
        tk->best_beta0 = st->true_beta0;
        memcpy(tk->best_pts, st->sel, sizeof(int) * st->M);
    }

    tk->iters = it;
    tk->accepts = acc;
    tk->refreshes = ref;
    tk->kicks = kicks;
    tk->upgrades = upg;

    int rc = verify_exact(tk->best_pts, tk->best_M);
    if (rc != 0) {
        fprintf(stderr, "ERROR T%d: verify failed rc=%d!\n", tk->tid, rc);
    } else if (tk->out_path[0]) {
        char cmt[256];
        snprintf(cmt, sizeof(cmt), "r2_p4_w09 tid=%d M=%d max=%.8f L4=%.8f b1=%.8f beta0=%.8f obj=%d",
                 tk->tid, tk->best_M, tk->best_max, tk->best_l4, tk->best_b1, tk->best_beta0, tk->save_obj);
        save_witness(tk->out_path, tk->best_pts, tk->best_M, cmt);
    }

    state_free(st);
    free(st);
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <mode:lift|flat|sweep> <input.txt> <out_dir> <seconds> [target_M]\n", argv[0]);
        return 1;
    }
    const char *mode = argv[1];
    const char *in_path = argv[2];
    const char *out_dir = argv[3];
    double seconds = atof(argv[4]);
    int arg_target_M = (argc >= 6) ? atoi(argv[5]) : 0;

    init_tables();
    int init_pts[MAX_M];
    int init_M = load_witness(in_path, init_pts);
    int rc = verify_exact(init_pts, init_M);
    if (rc != 0) {
        fprintf(stderr, "Input witness failed exact verify rc=%d\n", rc);
        return 1;
    }

    State *s0 = (State *)malloc(sizeof(State));
    state_init(s0);
    load_into_state(s0, init_pts, init_M);
    printf("Loaded %s: M=%d verify=OK max=%.6f L4=%.6f b1=%.6f beta0=%.6f (E_add_err check: %.3e)\n",
           in_path, init_M, s0->true_max, s0->true_l4, s0->true_b1, s0->true_beta0,
           fabs(((double)N * s0->E_add / pow((double)init_M, 4) - 1.0) - s0->true_l4));
    // Also check S_b1 error
    printf("  K_b1_err=%.3e\n",
           fabs(((double)N * s0->S_b1 / ((double)init_M * (N - init_M))) - s0->true_b1));
    state_free(s0);
    free(s0);

    // Quick flexibility diagnostic: how many vertices have free_n >= 2 when removed?
    {
        State *st = (State *)malloc(sizeof(State));
        state_init(st);
        load_into_state(st, init_pts, init_M);
        int flex = 0, max_fn = 0, sum_fn = 0;
        for (int p = 0; p < init_M; p++) {
            int u = st->sel[p];
            rem_vertex(st, p, 0);
            int fn = st->free_n;
            if (fn >= 2) flex++;
            if (fn > max_fn) max_fn = fn;
            sum_fn += fn;
            add_vertex(st, u, 0);
        }
        printf("  1-swap flexibility: %d/%d vertices have >=1 alt (max_free=%d, avg_free=%.2f)\n",
               flex, init_M, max_fn, (double)sum_fn / init_M);
        state_free(st);
        free(st);
    }

    int nthr = 8;
    Task tasks[8];
    pthread_t th[8];
    memset(tasks, 0, sizeof(tasks));

    int tM = (arg_target_M > 0) ? arg_target_M : init_M;

    if (strcmp(mode, "lift") == 0) {
        for (int t = 0; t < nthr; t++) {
            tasks[t].tid = t;
            tasks[t].mode = "lift";
            tasks[t].target_M = init_M;
            tasks[t].seconds = seconds;
            tasks[t].seed = 2026122100ULL + (uint64_t)t * 1009ULL;
            tasks[t].init_M = init_M;
            tasks[t].init_pts = init_pts;
            tasks[t].save_obj = 4;
            snprintf(tasks[t].out_path, sizeof(tasks[t].out_path), "%s/lift_t%d.txt", out_dir, t);
        }
    } else if (strcmp(mode, "flat") == 0) {
        // 8 diverse objectives at fixed M = tM:
        // T0,T4: min max|xhat|/M
        // T1,T5: min L4
        // T2,T6: min b1_share
        // T3,T7: joint (max + L4 + b1)
        double wm[8] = {1.0, 0.0, 0.0, 0.8, 0.6, 0.2, 0.2, 0.6};
        double ws[8] = {0.4, 0.0, 0.0, 0.4, 0.6, 0.0, 0.0, 0.4};
        double wl[8] = {0.02, 1.0, 0.0, 0.2, 0.05, 1.0, 0.05, 0.15};
        double wb[8] = {0.0, 0.0, 10.0, 3.0, 0.0, 0.0, 10.0, 4.0};
        double ts[8] = {0.04, 0.15, 0.04, 0.08, 0.02, 0.08, 0.02, 0.05};
        double te[8] = {0.0002, 0.001, 0.0002, 0.0005, 0.0001, 0.0005, 0.0001, 0.0002};
        int sobj[8] = {0, 1, 2, 3, 0, 1, 2, 3};
        const char *tag[8] = {"max", "l4", "b1", "joint", "maxk", "l4k", "b1k", "jointk"};
        for (int t = 0; t < nthr; t++) {
            tasks[t].tid = t;
            tasks[t].mode = "flat";
            tasks[t].target_M = tM;
            tasks[t].w_max = wm[t]; tasks[t].w_soft = ws[t];
            tasks[t].w_l4 = wl[t]; tasks[t].w_b1 = wb[t];
            tasks[t].t_start = ts[t]; tasks[t].t_end = te[t];
            tasks[t].seconds = seconds;
            tasks[t].seed = 2026122200ULL + (uint64_t)tM * 31ULL + (uint64_t)t * 1009ULL;
            tasks[t].init_M = init_M;
            tasks[t].init_pts = init_pts;
            tasks[t].save_obj = sobj[t];
            snprintf(tasks[t].out_path, sizeof(tasks[t].out_path), "%s/flat_M%d_%s.txt", out_dir, tM, tag[t]);
        }
    } else if (strcmp(mode, "sweep") == 0) {
        // 8 threads for 8 M values: 1117, 1116, 1115, 1114, 1113, 1112, 1110, 1109
        int ms[8] = {1117, 1116, 1115, 1114, 1113, 1112, 1110, 1109};
        for (int t = 0; t < nthr; t++) {
            tasks[t].tid = t;
            tasks[t].mode = "flat";
            tasks[t].target_M = ms[t];
            tasks[t].w_max = 1.0; tasks[t].w_soft = 0.5;
            tasks[t].w_l4 = 0.25; tasks[t].w_b1 = 2.0;
            tasks[t].t_start = 0.06; tasks[t].t_end = 0.0002;
            tasks[t].seconds = seconds;
            tasks[t].seed = 2026122300ULL + (uint64_t)ms[t] * 97ULL + (uint64_t)t * 1009ULL;
            tasks[t].init_M = init_M;
            tasks[t].init_pts = init_pts;
            tasks[t].save_obj = 3; // joint
            snprintf(tasks[t].out_path, sizeof(tasks[t].out_path), "%s/sweep_M%d_joint.txt", out_dir, ms[t]);
        }
    } else {
        fprintf(stderr, "Unknown mode %s\n", mode);
        return 1;
    }

    for (int t = 0; t < nthr; t++) pthread_create(&th[t], NULL, worker, &tasks[t]);
    for (int t = 0; t < nthr; t++) pthread_join(th[t], NULL);

    printf("--- Results (%s, %.1fs) ---\n", mode, seconds);
    for (int t = 0; t < nthr; t++) {
        Task *tk = &tasks[t];
        printf("T%d obj=%d M=%d max=%.6f L4=%.6f b1=%.6f beta0=%.6f | it=%ld acc=%ld ref=%ld kick=%ld upg=%ld\n",
               tk->tid, tk->save_obj, tk->best_M, tk->best_max, tk->best_l4, tk->best_b1, tk->best_beta0,
               tk->iters, tk->accepts, tk->refreshes, tk->kicks, tk->upgrades);
    }
    return 0;
}
