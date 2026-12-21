// Fast exact d=6 C_7^{box 6} independent-set flatness, anti-Bohr, & cavity-LNS optimizer (v2)
// Compile: clang -O3 -march=native -pthread -Wall opt_d6_v2.c -lm -o opt_d6_v2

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
#define WATCH_K 160
#define MAX_FREE 16384

static const int POW7[D] = {16807, 2401, 343, 49, 7, 1};
static const uint8_t SUB7[15] = {0,1,2,3,4,5,6,0,1,2,3,4,5,6,0};
static const uint8_t ADD7[14] = {0,1,2,3,4,5,6,0,1,2,3,4,5,6};
static const uint8_t IS_B[7] = {0,0,0,1,1,0,0};

static uint8_t COORD[N][D];
static int NEG_IDX[N];
static uint8_t B_VAL[N];
static float K_B1[N];
static float K_B0[N];
static double COS7[7], SIN7[7];
static double W_RE[7][7], W_IM[7][7];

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
        int t = idx, neg = 0, b = 0;
        for (int j = D - 1; j >= 0; j--) {
            int c = t % 7;
            t /= 7;
            COORD[idx][j] = (uint8_t)c;
            neg += (c == 0 ? 0 : 7 - c) * POW7[j];
            b += IS_B[c];
        }
        NEG_IDX[idx] = neg;
        B_VAL[idx] = (uint8_t)b;
        double kb1 = 0.0, kb0 = 1.0;
        for (int j = 0; j < D; j++) {
            kb0 *= f0[COORD[idx][j]];
            double p = f1[COORD[idx][j]];
            for (int k = 0; k < D; k++) if (k != j) p *= f0[COORD[idx][k]];
            kb1 += p;
        }
        K_B1[idx] = (float)kb1;
        K_B0[idx] = (float)kb0;
    }
}

static inline int lee_inf(int u, int v) {
    int mx = 0;
    for (int j = 0; j < D; j++) {
        int df = abs((int)COORD[u][j] - (int)COORD[v][j]);
        if (df > 3) df = 7 - df;
        if (df > mx) mx = df;
    }
    return mx;
}

static inline int lee_l1(int u, int v) {
    int s = 0;
    for (int j = 0; j < D; j++) {
        int df = abs((int)COORD[u][j] - (int)COORD[v][j]);
        if (df > 3) df = 7 - df;
        s += df;
    }
    return s;
}

static inline int diff_idx(int u, int v) {
    return SUB7[7 + COORD[u][0] - COORD[v][0]] * 16807
         + SUB7[7 + COORD[u][1] - COORD[v][1]] * 2401
         + SUB7[7 + COORD[u][2] - COORD[v][2]] * 343
         + SUB7[7 + COORD[u][3] - COORD[v][3]] * 49
         + SUB7[7 + COORD[u][4] - COORD[v][4]] * 7
         + SUB7[7 + COORD[u][5] - COORD[v][5]];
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

typedef struct { uint64_t s; } RNG;
static inline uint64_t rng_next(RNG *r) {
    uint64_t x = r->s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    r->s = x;
    return x * 2685821657736338717ULL;
}
static inline double rng_dbl(RNG *r) { return (rng_next(r) >> 11) * (1.0 / 9007199254740992.0); }
static inline int rng_int(RNG *r, int n) { return (int)(rng_next(r) % (uint64_t)n); }

typedef struct {
    int M;
    int sel[MAX_M];
    int pos_in_sel[N];
    uint8_t sel_c0[MAX_M], sel_c1[MAX_M], sel_c2[MAX_M];
    uint8_t sel_c3[MAX_M], sel_c4[MAX_M], sel_c5[MAX_M];

    uint8_t conf[N];
    int free_list[MAX_FREE];
    int free_pos[N];
    int free_n;

    uint16_t r_diff[N];
    int64_t E_add;
    double S_b1;
    double S_b0;

    int w_n;
    uint8_t w_chi[WATCH_K][D];
    double w_re[WATCH_K], w_im[WATCH_K];

    double *fft_re, *fft_im;
    double true_max, true_l4, true_b1, true_beta0;
} State;

static void state_init(State *st) {
    memset(st->pos_in_sel, -1, sizeof(st->pos_in_sel));
    memset(st->conf, 0, sizeof(st->conf));
    memset(st->free_pos, -1, sizeof(st->free_pos));
    memset(st->r_diff, 0, sizeof(st->r_diff));
    st->M = 0; st->free_n = 0; st->E_add = 0; st->S_b1 = 0.0; st->S_b0 = 0.0; st->w_n = 0;
    st->fft_re = (double *)malloc(sizeof(double) * N);
    st->fft_im = (double *)malloc(sizeof(double) * N);
}
static void state_free(State *st) { free(st->fft_re); free(st->fft_im); }

static inline void free_add(State *st, int v) {
    if (st->free_pos[v] >= 0 || st->free_n >= MAX_FREE) return;
    st->free_pos[v] = st->free_n;
    st->free_list[st->free_n++] = v;
}
static inline void free_del(State *st, int v) {
    int p = st->free_pos[v];
    if (p < 0) return;
    int last = st->free_list[--st->free_n];
    st->free_list[p] = last;
    st->free_pos[last] = p;
    st->free_pos[v] = -1;
}

static inline void conf_inc(State *st, int v) {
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
        if (st->conf[nb]++ == 0 && st->free_pos[nb] >= 0) free_del(st, nb);
    }}}}}}
}

static inline void conf_dec(State *st, int v) {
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
        if (--st->conf[nb] == 0) free_add(st, nb);
    }}}}}}
}

static void fourier_add_v(State *st, int v, int m) {
    st->E_add += 2 * (int64_t)st->r_diff[0] + 1;
    st->r_diff[0]++;
    double sb1 = K_B1[0], sb0 = K_B0[0];
    int v0 = COORD[v][0], v1 = COORD[v][1], v2 = COORD[v][2];
    int v3 = COORD[v][3], v4 = COORD[v][4], v5 = COORD[v][5];
    for (int i = 0; i < m; i++) {
        int d = SUB7[7 + v0 - st->sel_c0[i]] * 16807
              + SUB7[7 + v1 - st->sel_c1[i]] * 2401
              + SUB7[7 + v2 - st->sel_c2[i]] * 343
              + SUB7[7 + v3 - st->sel_c3[i]] * 49
              + SUB7[7 + v4 - st->sel_c4[i]] * 7
              + SUB7[7 + v5 - st->sel_c5[i]];
        int nd = NEG_IDX[d];
        st->E_add += 2 * (int64_t)st->r_diff[d] + 1; st->r_diff[d]++;
        st->E_add += 2 * (int64_t)st->r_diff[nd] + 1; st->r_diff[nd]++;
        sb1 += 2.0 * (double)K_B1[d];
        sb0 += 2.0 * (double)K_B0[d];
    }
    st->S_b1 += sb1;
    st->S_b0 += sb0;
    for (int k = 0; k < st->w_n; k++) {
        int dot = (st->w_chi[k][0]*v0 + st->w_chi[k][1]*v1 + st->w_chi[k][2]*v2
                 + st->w_chi[k][3]*v3 + st->w_chi[k][4]*v4 + st->w_chi[k][5]*v5) % 7;
        st->w_re[k] += COS7[dot];
        st->w_im[k] += SIN7[dot];
    }
}

static void fourier_rem_v(State *st, int v, int m_after) {
    st->E_add += -2 * (int64_t)st->r_diff[0] + 1;
    st->r_diff[0]--;
    double sb1 = K_B1[0], sb0 = K_B0[0];
    int v0 = COORD[v][0], v1 = COORD[v][1], v2 = COORD[v][2];
    int v3 = COORD[v][3], v4 = COORD[v][4], v5 = COORD[v][5];
    for (int i = 0; i < m_after; i++) {
        int d = SUB7[7 + v0 - st->sel_c0[i]] * 16807
              + SUB7[7 + v1 - st->sel_c1[i]] * 2401
              + SUB7[7 + v2 - st->sel_c2[i]] * 343
              + SUB7[7 + v3 - st->sel_c3[i]] * 49
              + SUB7[7 + v4 - st->sel_c4[i]] * 7
              + SUB7[7 + v5 - st->sel_c5[i]];
        int nd = NEG_IDX[d];
        st->E_add += -2 * (int64_t)st->r_diff[d] + 1; st->r_diff[d]--;
        st->E_add += -2 * (int64_t)st->r_diff[nd] + 1; st->r_diff[nd]--;
        sb1 += 2.0 * (double)K_B1[d];
        sb0 += 2.0 * (double)K_B0[d];
    }
    st->S_b1 -= sb1;
    st->S_b0 -= sb0;
    for (int k = 0; k < st->w_n; k++) {
        int dot = (st->w_chi[k][0]*v0 + st->w_chi[k][1]*v1 + st->w_chi[k][2]*v2
                 + st->w_chi[k][3]*v3 + st->w_chi[k][4]*v4 + st->w_chi[k][5]*v5) % 7;
        st->w_re[k] -= COS7[dot];
        st->w_im[k] -= SIN7[dot];
    }
}

static void add_vertex(State *st, int v, int update_f) {
    conf_inc(st, v);
    int m = st->M;
    if (update_f) fourier_add_v(st, v, m);
    st->sel[m] = v;
    st->pos_in_sel[v] = m;
    st->sel_c0[m] = COORD[v][0]; st->sel_c1[m] = COORD[v][1]; st->sel_c2[m] = COORD[v][2];
    st->sel_c3[m] = COORD[v][3]; st->sel_c4[m] = COORD[v][4]; st->sel_c5[m] = COORD[v][5];
    st->M = m + 1;
}

static void rem_vertex(State *st, int pos, int update_f) {
    int v = st->sel[pos];
    int last_pos = --st->M;
    int last_v = st->sel[last_pos];
    st->sel[pos] = last_v;
    st->pos_in_sel[last_v] = pos;
    st->pos_in_sel[v] = -1;
    st->sel_c0[pos] = st->sel_c0[last_pos]; st->sel_c1[pos] = st->sel_c1[last_pos];
    st->sel_c2[pos] = st->sel_c2[last_pos]; st->sel_c3[pos] = st->sel_c3[last_pos];
    st->sel_c4[pos] = st->sel_c4[last_pos]; st->sel_c5[pos] = st->sel_c5[last_pos];
    if (update_f) fourier_rem_v(st, v, last_pos);
    conf_dec(st, v);
}

// Fast delta evaluation of adding v to current state (WITHOUT mutating state or conf!)
static inline void eval_add_delta(const State *st, int v, int64_t *dE, double *dSb1, double *dMx, double *dSf,
                                  int use_max, int use_l4, int use_b1) {
    int m = st->M;
    int v0 = COORD[v][0], v1 = COORD[v][1], v2 = COORD[v][2];
    int v3 = COORD[v][3], v4 = COORD[v][4], v5 = COORD[v][5];
    int64_t de = 0;
    double sb1 = 0.0;
    if (use_l4 || use_b1) {
        if (use_l4) de = 2 * (int64_t)st->r_diff[0] + 1;
        if (use_b1) sb1 = K_B1[0];
        for (int i = 0; i < m; i++) {
            int d = SUB7[7 + v0 - st->sel_c0[i]] * 16807
                  + SUB7[7 + v1 - st->sel_c1[i]] * 2401
                  + SUB7[7 + v2 - st->sel_c2[i]] * 343
                  + SUB7[7 + v3 - st->sel_c3[i]] * 49
                  + SUB7[7 + v4 - st->sel_c4[i]] * 7
                  + SUB7[7 + v5 - st->sel_c5[i]];
            if (use_l4) {
                int nd = NEG_IDX[d];
                // slight rare approx when 2v = a+b (order 1 in 1000); refreshed exactly on FFT!
                de += 2 * (int64_t)(st->r_diff[d] + st->r_diff[nd] + 1);
            }
            if (use_b1) sb1 += 2.0 * (double)K_B1[d];
        }
    }
    *dE = de;
    *dSb1 = sb1;
    if (use_max) {
        double M1 = (double)(m + 1);
        double invM = 1.0 / M1;
        double mx = 0.0, s8 = 0.0;
        for (int k = 0; k < st->w_n; k++) {
            int dot = (st->w_chi[k][0]*v0 + st->w_chi[k][1]*v1 + st->w_chi[k][2]*v2
                     + st->w_chi[k][3]*v3 + st->w_chi[k][4]*v4 + st->w_chi[k][5]*v5) % 7;
            double rr = st->w_re[k] + COS7[dot];
            double ii = st->w_im[k] + SIN7[dot];
            double p2 = (rr*rr + ii*ii) * invM * invM;
            if (p2 > mx) mx = p2;
            double p4 = p2 * p2;
            s8 += p4 * p4;
        }
        *dMx = sqrt(mx);
        *dSf = pow(s8, 0.125);
    } else {
        *dMx = 0.0; *dSf = 0.0;
    }
}

static void rebuild_free_list(State *st) {
    memset(st->free_pos, -1, sizeof(st->free_pos));
    st->free_n = 0;
    for (int v = 0; v < N; v++) if (st->conf[v] == 0) free_add(st, v);
}

static void rebuild_fourier_from_scratch(State *st) {
    memset(st->r_diff, 0, sizeof(st->r_diff));
    st->E_add = 0; st->S_b1 = 0.0; st->S_b0 = 0.0;
    int m = st->M;
    st->r_diff[0] = (uint16_t)m;
    double sb1 = m * (double)K_B1[0];
    double sb0 = m * (double)K_B0[0];
    for (int i = 0; i < m; i++) {
        int u = st->sel[i];
        for (int j = i + 1; j < m; j++) {
            int d = diff_idx(u, st->sel[j]);
            st->r_diff[d]++; st->r_diff[NEG_IDX[d]]++;
            sb1 += 2.0 * (double)K_B1[d];
            sb0 += 2.0 * (double)K_B0[d];
        }
    }
    int64_t ea = 0;
    for (int w = 0; w < N; w++) { int64_t r = st->r_diff[w]; ea += r * r; }
    st->E_add = ea; st->S_b1 = sb1; st->S_b0 = sb0;
}

typedef struct { int idx; double p2; } ModeItem;
static int cmp_mode_desc(const void *a, const void *b) {
    double da = ((const ModeItem *)a)->p2, db = ((const ModeItem *)b)->p2;
    return (db > da) - (db < da);
}

static void refresh_fft_and_watchlist(State *st) {
    memset(st->fft_re, 0, sizeof(double) * N);
    memset(st->fft_im, 0, sizeof(double) * N);
    for (int i = 0; i < st->M; i++) st->fft_re[st->sel[i]] = 1.0;
    fft6d(st->fft_re, st->fft_im);

    double M = (double)st->M;
    double M2 = M * M, M4 = M2 * M2;
    double sum_p4 = 0.0, sum_b1 = 0.0, sum_b0 = 0.0, max_p2 = 0.0;
    double tot_ndc = (double)N * M - M2;

    ModeItem top[WATCH_K];
    int tn = 0, min_pos = 0;
    double min_top = 0.0;

    for (int idx = 1; idx < N; idx++) {
        double rr = st->fft_re[idx], ii = st->fft_im[idx];
        double p2 = rr * rr + ii * ii;
        sum_p4 += p2 * p2;
        if (B_VAL[idx] == 1) sum_b1 += p2;
        else if (B_VAL[idx] == 0) sum_b0 += p2;
        if (p2 > max_p2) max_p2 = p2;
        if (idx < NEG_IDX[idx]) {
            if (tn < WATCH_K) {
                top[tn].idx = idx; top[tn].p2 = p2;
                if (tn == 0 || p2 < min_top) { min_top = p2; min_pos = tn; }
                tn++;
            } else if (p2 > min_top) {
                top[min_pos].idx = idx; top[min_pos].p2 = p2;
                min_top = top[0].p2; min_pos = 0;
                for (int k = 1; k < WATCH_K; k++) if (top[k].p2 < min_top) { min_top = top[k].p2; min_pos = k; }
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

static inline double state_energy(const State *st, double wm, double ws, double wl, double wb) {
    double M = (double)st->M;
    double e = 0.0;
    if (wl != 0.0) e += wl * ((double)N * (double)st->E_add / (M*M*M*M) - 1.0);
    if (wb != 0.0) e += wb * ((double)N * st->S_b1 / (M * ((double)N - M)));
    if (wm != 0.0 || ws != 0.0) {
        double invM = 1.0 / M, mx = 0.0, s8 = 0.0;
        for (int k = 0; k < st->w_n; k++) {
            double p2 = (st->w_re[k]*st->w_re[k] + st->w_im[k]*st->w_im[k]) * invM * invM;
            if (p2 > mx) mx = p2;
            double p4 = p2 * p2; s8 += p4 * p4;
        }
        e += wm * sqrt(mx) + ws * pow(s8, 0.125);
    }
    return e;
}

static int load_witness(const char *path, int *out_pts) {
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    char line[256]; int m = 0;
    while (fgets(line, sizeof(line), f)) {
        char *p = line; while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0' || *p == '\n' || *p == '#') continue;
        int c[D];
        if (sscanf(p, "%d %d %d %d %d %d", &c[0],&c[1],&c[2],&c[3],&c[4],&c[5]) == D) {
            int idx = 0; for (int j = 0; j < D; j++) idx = idx * 7 + c[j];
            out_pts[m++] = idx;
        }
    }
    fclose(f); return m;
}
static void save_witness(const char *path, const int *pts, int M, const char *comment) {
    FILE *f = fopen(path, "w");
    if (!f) return;
    if (comment) fprintf(f, "# %s\n", comment);
    for (int i = 0; i < M; i++) {
        int idx = pts[i];
        fprintf(f, "%d %d %d %d %d %d\n", COORD[idx][0],COORD[idx][1],COORD[idx][2],COORD[idx][3],COORD[idx][4],COORD[idx][5]);
    }
    fclose(f);
}
static int verify_exact(const int *pts, int M) {
    for (int i = 0; i < M; i++) for (int j = i + 1; j < M; j++) {
        if (pts[i] == pts[j]) return 1;
        if (lee_inf(pts[i], pts[j]) <= 1) return 2;
    }
    return 0;
}
static void load_into_state(State *st, const int *pts, int M) {
    memset(st->pos_in_sel, -1, sizeof(st->pos_in_sel));
    memset(st->conf, 0, sizeof(st->conf));
    memset(st->free_pos, -1, sizeof(st->free_pos));
    st->M = 0; st->free_n = 0;
    for (int i = 0; i < M; i++) add_vertex(st, pts[i], 0);
    rebuild_free_list(st);
    rebuild_fourier_from_scratch(st);
    refresh_fft_and_watchlist(st);
}

// Fast exact greedy fill for lift/cavity modes (no Fourier)
static void greedy_fill_random(State *st, RNG *rng) {
    while (st->free_n > 0) add_vertex(st, st->free_list[rng_int(rng, st->free_n)], 0);
}

typedef struct {
    int tid;
    const char *mode; // "flat", "sweep", "lift_cavity"
    int target_M;
    int allow_lift;
    double wm, ws, wl, wb;
    double t_start, t_end;
    double seconds;
    uint64_t seed;
    int init_M;
    const int *init_pts;
    int save_obj; // 0=max, 1=l4, 2=b1, 3=joint, 4=lift
    int cavity_k;
    int peak_kick_every;
    char out_path[512];

    int best_M;
    double best_max, best_l4, best_b1, best_beta0, best_score;
    int best_pts[MAX_M];
    long iters, accepts, refreshes, kicks, upgrades;
} Task;

static double score_true(const State *st, int save_obj) {
    if (save_obj == 0) return st->true_max;
    if (save_obj == 1) return st->true_l4;
    if (save_obj == 2) return st->true_b1;
    if (save_obj == 3) return st->true_max + 0.15 * st->true_l4 + 2.5 * st->true_b1;
    return -(double)st->M;
}

static void maybe_update_best(State *st, Task *tk) {
    refresh_fft_and_watchlist(st);
    double sc = score_true(st, tk->save_obj);
    if ((tk->allow_lift && st->M > tk->best_M) || (st->M == tk->best_M && sc < tk->best_score)) {
        tk->best_score = sc;
        tk->best_M = st->M;
        tk->best_max = st->true_max;
        tk->best_l4 = st->true_l4;
        tk->best_b1 = st->true_b1;
        tk->best_beta0 = st->true_beta0;
        memcpy(tk->best_pts, st->sel, sizeof(int) * st->M);
    }
}

static void *worker(void *arg) {
    Task *tk = (Task *)arg;
    RNG rng = {tk->seed ^ 0x9e3779b97f4a7c15ULL};
    State *st = (State *)malloc(sizeof(State));
    state_init(st);
    load_into_state(st, tk->init_pts, tk->init_M);

    int use_max = (tk->wm != 0.0 || tk->ws != 0.0);
    int use_l4 = (tk->wl != 0.0);
    int use_b1 = (tk->wb != 0.0);

    // Drop down to target_M if init_M > target_M (biased to drop peak-feeding / high-energy vertices!)
    if (st->M > tk->target_M) {
        while (st->M > tk->target_M) {
            int best_p = rng_int(&rng, st->M);
            double best_e = 1e30;
            int trials = 30;
            for (int tr = 0; tr < trials; tr++) {
                int p = rng_int(&rng, st->M);
                int u = st->sel[p];
                rem_vertex(st, p, 1);
                double e = state_energy(st, tk->wm, tk->ws, tk->wl, tk->wb);
                add_vertex(st, u, 1);
                if (e < best_e) { best_e = e; best_p = p; }
            }
            rem_vertex(st, best_p, 1);
        }
        rebuild_fourier_from_scratch(st);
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
    int is_lift = (strcmp(tk->mode, "lift_cavity") == 0);
    double cur_e = is_lift ? 0.0 : state_energy(st, tk->wm, tk->ws, tk->wl, tk->wb);

    int bk_pts[MAX_M];

    while (1) {
        if ((it & 2047) == 0) {
            clock_gettime(CLOCK_MONOTONIC, &ts1);
            double elapsed = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);
            if (elapsed >= tk->seconds) break;
        }
        it++;

        if (is_lift) {
            // Cavity ruin-and-recreate every 128 iterations on half the threads, else fast 1-swap + 1-2 upgrade
            if ((it & 255) == 0) {
                int anchor = st->sel[rng_int(&rng, st->M)];
                int save_M = st->M;
                memcpy(bk_pts, st->sel, sizeof(int) * save_M);
                // Find vertices in local spatial ball around anchor
                int rad = 2 + (tk->tid & 1); // L_inf rad 2 or 3? L1 <= 4..6!
                int max_rem = 10 + rng_int(&rng, 25);
                int cands[MAX_M], nc = 0;
                for (int i = 0; i < st->M; i++) {
                    if (lee_l1(anchor, st->sel[i]) <= 2 + (tk->tid % 4)) cands[nc++] = st->sel[i];
                }
                if (nc > max_rem) nc = max_rem;
                for (int r = 0; r < nc; r++) {
                    int p = st->pos_in_sel[cands[r]];
                    if (p >= 0) rem_vertex(st, p, 0);
                }
                // Try multiple random greedy fills inside the cavity!
                int best_fill_M = 0;
                int best_fill[MAX_M];
                int cav_base_M = st->M;
                int cav_base[MAX_M];
                memcpy(cav_base, st->sel, sizeof(int) * cav_base_M);
                int tries = 6;
                for (int tr = 0; tr < tries; tr++) {
                    if (tr > 0) {
                        // restore cav_base quickly
                        while (st->M > cav_base_M) rem_vertex(st, st->M - 1, 0);
                    }
                    greedy_fill_random(st, &rng);
                    if (st->M > best_fill_M) {
                        best_fill_M = st->M;
                        memcpy(best_fill, st->sel, sizeof(int) * best_fill_M);
                    }
                }
                kicks++;
                if (best_fill_M > save_M) {
                    load_into_state(st, best_fill, best_fill_M);
                    if (st->M > tk->best_M) {
                        tk->best_M = st->M;
                        memcpy(tk->best_pts, st->sel, sizeof(int) * st->M);
                        upg++;
                        printf("[CAVITY UPGRADE T%d!] M=%d\n", tk->tid, st->M);
                        fflush(stdout);
                    }
                } else if (best_fill_M == save_M && rng_dbl(&rng) < 0.7) {
                    // Accept lateral plateau move to diversify!
                    while (st->M > cav_base_M) rem_vertex(st, st->M - 1, 0);
                    for (int i = cav_base_M; i < best_fill_M; i++) add_vertex(st, best_fill[i], 0);
                    acc++;
                } else {
                    // Restore bk_pts
                    memset(st->pos_in_sel, -1, sizeof(st->pos_in_sel));
                    memset(st->conf, 0, sizeof(st->conf));
                    memset(st->free_pos, -1, sizeof(st->free_pos));
                    st->M = 0; st->free_n = 0;
                    for (int i = 0; i < save_M; i++) add_vertex(st, bk_pts[i], 0);
                    rebuild_free_list(st);
                }
                continue;
            }
            // Fast 1-swap / 1-2 upgrade
            int p = rng_int(&rng, st->M);
            int u = st->sel[p];
            rem_vertex(st, p, 0);
            if (st->free_n >= 2) {
                int added = 0;
                int tries = (st->free_n < 8) ? (st->free_n * st->free_n) : 24;
                for (int tr = 0; tr < tries; tr++) {
                    int i1 = rng_int(&rng, st->free_n), i2 = rng_int(&rng, st->free_n);
                    if (i1 == i2) continue;
                    int a = st->free_list[i1], b = st->free_list[i2];
                    if (lee_inf(a, b) >= 2) {
                        add_vertex(st, a, 0); add_vertex(st, b, 0);
                        greedy_fill_random(st, &rng);
                        added = 1; break;
                    }
                }
                if (added) {
                    if (st->M > tk->best_M) {
                        tk->best_M = st->M;
                        memcpy(tk->best_pts, st->sel, sizeof(int) * st->M);
                        upg++;
                        printf("[1-2 UPGRADE T%d!] M=%d\n", tk->tid, st->M);
                        fflush(stdout);
                    }
                    acc++;
                    continue;
                }
                int nv = st->free_list[rng_int(&rng, st->free_n)];
                add_vertex(st, nv, 0);
                acc++;
            } else {
                add_vertex(st, u, 0);
            }
            continue;
        }

        // FLAT / SWEEP MODE
        double progress = (double)(it % 150000) / 150000.0;
        double temp = tk->t_start * pow(tk->t_end / tk->t_start, progress);

        // Occasional peak-killer / cavity LNS kick (preserves exact target_M!)
        if (tk->peak_kick_every > 0 && (it % tk->peak_kick_every == 0) && st->w_n > 0) {
            int save_M = st->M;
            memcpy(bk_pts, st->sel, sizeof(int) * save_M);
            int mode = rng_int(&rng, 2);
            if (mode == 0) {
                // Remove k vertices that align most strongly with top peak chi[0]
                int k = 4 + rng_int(&rng, 10);
                double pr = st->w_re[0], pi = st->w_im[0];
                double norm = sqrt(pr*pr + pi*pi) + 1e-12;
                pr /= norm; pi /= norm;
                int c0 = st->w_chi[0][0], c1 = st->w_chi[0][1], c2 = st->w_chi[0][2];
                int c3 = st->w_chi[0][3], c4 = st->w_chi[0][4], c5 = st->w_chi[0][5];
                int pick[20], np = 0;
                for (int r = 0; r < k && st->M > 0; r++) {
                    int best_p = 0; double best_al = -1e9;
                    for (int tr = 0; tr < 20; tr++) {
                        int p = rng_int(&rng, st->M);
                        int dot = (c0*st->sel_c0[p]+c1*st->sel_c1[p]+c2*st->sel_c2[p]+c3*st->sel_c3[p]+c4*st->sel_c4[p]+c5*st->sel_c5[p]) % 7;
                        double al = COS7[dot]*pr + SIN7[dot]*pi;
                        if (al > best_al) { best_al = al; best_p = p; }
                    }
                    rem_vertex(st, best_p, 1);
                    pick[np++] = best_p;
                }
            } else {
                // Remove k random vertices in a spatial cavity
                int anchor = st->sel[rng_int(&rng, st->M)];
                int k = 3 + rng_int(&rng, 8);
                int cands[64], nc = 0;
                for (int i = 0; i < st->M && nc < 64; i++) {
                    if (lee_l1(anchor, st->sel[i]) <= 5) cands[nc++] = st->sel[i];
                }
                if (nc > k) nc = k;
                for (int r = 0; r < nc; r++) {
                    int p = st->pos_in_sel[cands[r]];
                    if (p >= 0) rem_vertex(st, p, 1);
                }
            }
            // Refill to target_M picking best free vertex among random subset
            while (st->M < tk->target_M && st->free_n > 0) {
                int best_f = st->free_list[rng_int(&rng, st->free_n)];
                double best_score = 1e30;
                int ftr = (st->free_n < 16) ? st->free_n : 16;
                for (int tr = 0; tr < ftr; tr++) {
                    int fv = (ftr == st->free_n) ? st->free_list[tr] : st->free_list[rng_int(&rng, st->free_n)];
                    int64_t dE; double dSb1, dMx, dSf;
                    eval_add_delta(st, fv, &dE, &dSb1, &dMx, &dSf, use_max, use_l4, use_b1);
                    double M1 = (double)(st->M + 1);
                    double sc = tk->wm * dMx + tk->ws * dSf
                              + (use_l4 ? tk->wl * ((double)N * (double)(st->E_add + dE) / (M1*M1*M1*M1) - 1.0) : 0.0)
                              + (use_b1 ? tk->wb * ((double)N * (st->S_b1 + dSb1) / (M1 * ((double)N - M1))) : 0.0);
                    if (sc < best_score) { best_score = sc; best_f = fv; }
                }
                add_vertex(st, best_f, 1);
            }
            if (st->M == tk->target_M) {
                rebuild_fourier_from_scratch(st);
                double ne = state_energy(st, tk->wm, tk->ws, tk->wl, tk->wb);
                if (ne <= cur_e || rng_dbl(&rng) < exp(-(ne - cur_e) / (temp * 3.0 + 1e-6))) {
                    kicks++;
                    cur_e = ne;
                    since_ref += 100;
                    if (since_ref >= 100) {
                        maybe_update_best(st, tk);
                        ref++; since_ref = 0;
                        cur_e = state_energy(st, tk->wm, tk->ws, tk->wl, tk->wb);
                    }
                    continue;
                }
            }
            load_into_state(st, bk_pts, save_M);
            cur_e = state_energy(st, tk->wm, tk->ws, tk->wl, tk->wb);
            continue;
        }

        // Fast 1-1 swap (evaluate ALL/sampled free candidates WITHOUT mutating conf!)
        int p = rng_int(&rng, st->M);
        int u = st->sel[p];
        rem_vertex(st, p, 1);
        if (st->free_n <= 1) {
            add_vertex(st, u, 1);
            continue;
        }
        int best_nv = -1;
        double best_ne = 1e30;
        int cands = 0;
        for (int fi = 0; fi < st->free_n && cands < 6; fi++) {
            int fv = st->free_list[fi];
            if (fv == u) continue;
            cands++;
            int64_t dE; double dSb1, dMx, dSf;
            eval_add_delta(st, fv, &dE, &dSb1, &dMx, &dSf, use_max, use_l4, use_b1);
            double M1 = (double)(st->M + 1);
            double ne = tk->wm * dMx + tk->ws * dSf
                      + (use_l4 ? tk->wl * ((double)N * (double)(st->E_add + dE) / (M1*M1*M1*M1) - 1.0) : 0.0)
                      + (use_b1 ? tk->wb * ((double)N * (st->S_b1 + dSb1) / (M1 * ((double)N - M1))) : 0.0);
            if (ne < best_ne) { best_ne = ne; best_nv = fv; }
        }
        if (best_nv >= 0 && (best_ne <= cur_e || rng_dbl(&rng) < exp(-(best_ne - cur_e) / temp))) {
            add_vertex(st, best_nv, 1);
            // Only upgrade if explicitly allowed!
            if (tk->allow_lift && st->free_n > 0) {
                while (st->free_n > 0) add_vertex(st, st->free_list[rng_int(&rng, st->free_n)], 1);
                rebuild_fourier_from_scratch(st);
                maybe_update_best(st, tk);
                upg++;
                printf("[LIFT+FLAT T%d!] Reached M=%d max=%.6f L4=%.6f b1=%.6f\n",
                       tk->tid, st->M, st->true_max, st->true_l4, st->true_b1);
                fflush(stdout);
                tk->target_M = st->M;
            }
            cur_e = state_energy(st, tk->wm, tk->ws, tk->wl, tk->wb);
            acc++;
            since_ref++;
            if (since_ref >= 120) {
                // Keep E_add bit-exact every refresh (eval_add_delta didn't affect state, only fourier_add/rem did)
                maybe_update_best(st, tk);
                ref++; since_ref = 0;
                cur_e = state_energy(st, tk->wm, tk->ws, tk->wl, tk->wb);
            }
        } else {
            add_vertex(st, u, 1);
        }
    }

    if (is_lift) {
        int rc = verify_exact(tk->best_pts, tk->best_M);
        if (rc == 0) {
            load_into_state(st, tk->best_pts, tk->best_M);
            tk->best_max = st->true_max; tk->best_l4 = st->true_l4;
            tk->best_b1 = st->true_b1; tk->best_beta0 = st->true_beta0;
        }
    } else {
        maybe_update_best(st, tk);
    }

    tk->iters = it; tk->accepts = acc; tk->refreshes = ref; tk->kicks = kicks; tk->upgrades = upg;
    int rc = verify_exact(tk->best_pts, tk->best_M);
    if (rc != 0) fprintf(stderr, "ERROR T%d verify failed rc=%d\n", tk->tid, rc);
    else if (tk->out_path[0]) {
        char cmt[256];
        snprintf(cmt, sizeof(cmt), "r2_p4_w09 v2 tid=%d M=%d max=%.8f L4=%.8f b1=%.8f beta0=%.8f obj=%d",
                 tk->tid, tk->best_M, tk->best_max, tk->best_l4, tk->best_b1, tk->best_beta0, tk->save_obj);
        save_witness(tk->out_path, tk->best_pts, tk->best_M, cmt);
    }
    state_free(st); free(st);
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <mode:lift_cavity|flat|sweep|b1_push> <input.txt> <out_dir> <seconds> [target_M]\n", argv[0]);
        return 1;
    }
    const char *mode = argv[1];
    const char *in_path = argv[2];
    const char *out_dir = argv[3];
    double seconds = atof(argv[4]);
    int arg_tM = (argc >= 6) ? atoi(argv[5]) : 0;

    init_tables();
    int init_pts[MAX_M];
    int init_M = load_witness(in_path, init_pts);
    if (verify_exact(init_pts, init_M) != 0) { fprintf(stderr, "Bad input!\n"); return 1; }

    State *s0 = (State *)malloc(sizeof(State));
    state_init(s0); load_into_state(s0, init_pts, init_M);
    printf("Loaded %s: M=%d max=%.6f L4=%.6f b1=%.6f beta0=%.6f (E_err=%.2e K_b1_err=%.2e)\n",
           in_path, init_M, s0->true_max, s0->true_l4, s0->true_b1, s0->true_beta0,
           fabs(((double)N*s0->E_add/pow((double)init_M,4)-1.0)-s0->true_l4),
           fabs(((double)N*s0->S_b1/((double)init_M*(N-init_M)))-s0->true_b1));
    state_free(s0); free(s0);

    int nthr = 8;
    Task tasks[8]; pthread_t th[8];
    memset(tasks, 0, sizeof(tasks));
    int tM = (arg_tM > 0) ? arg_tM : init_M;

    if (strcmp(mode, "lift_cavity") == 0) {
        for (int t = 0; t < nthr; t++) {
            tasks[t].tid = t; tasks[t].mode = "lift_cavity";
            tasks[t].target_M = init_M; tasks[t].allow_lift = 1;
            tasks[t].seconds = seconds;
            tasks[t].seed = 2026123100ULL + (uint64_t)t * 1009ULL;
            tasks[t].init_M = init_M; tasks[t].init_pts = init_pts;
            tasks[t].save_obj = 4;
            snprintf(tasks[t].out_path, sizeof(tasks[t].out_path), "%s/lift_cav_t%d.txt", out_dir, t);
        }
    } else if (strcmp(mode, "flat") == 0) {
        double wm[8] = {1.0, 0.0, 0.0, 0.8, 1.0, 0.2, 0.0, 0.8};
        double ws[8] = {0.5, 0.0, 0.0, 0.5, 0.8, 0.0, 0.0, 0.5};
        double wl[8] = {0.02, 1.0, 0.0, 0.2, 0.05, 1.0, 0.02, 0.15};
        double wb[8] = {0.0, 0.0, 10.0, 3.0, 0.0, 0.0, 10.0, 4.0};
        double ts[8] = {0.05, 0.20, 0.05, 0.10, 0.03, 0.15, 0.03, 0.08};
        double te[8] = {0.0001, 0.0005, 0.0001, 0.0003, 0.00005, 0.0005, 0.00005, 0.0002};
        int sobj[8] = {0, 1, 2, 3, 0, 1, 2, 3};
        int pke[8]  = {1500, 3000, 3000, 2000, 600, 1200, 1200, 800};
        const char *tag[8] = {"max", "l4", "b1", "joint", "maxk", "l4k", "b1k", "jointk"};
        for (int t = 0; t < nthr; t++) {
            tasks[t].tid = t; tasks[t].mode = "flat";
            tasks[t].target_M = tM; tasks[t].allow_lift = 0;
            tasks[t].wm = wm[t]; tasks[t].ws = ws[t]; tasks[t].wl = wl[t]; tasks[t].wb = wb[t];
            tasks[t].t_start = ts[t]; tasks[t].t_end = te[t];
            tasks[t].seconds = seconds;
            tasks[t].seed = 2026123200ULL + (uint64_t)tM * 37ULL + (uint64_t)t * 1009ULL;
            tasks[t].init_M = init_M; tasks[t].init_pts = init_pts;
            tasks[t].save_obj = sobj[t]; tasks[t].peak_kick_every = pke[t];
            snprintf(tasks[t].out_path, sizeof(tasks[t].out_path), "%s/v2_M%d_%s.txt", out_dir, tM, tag[t]);
        }
    } else if (strcmp(mode, "sweep") == 0) {
        // Exact fixed-M sweep! M = 1117, 1116, 1115, 1114, 1113, 1112, 1110, 1109
        int ms[8] = {1117, 1116, 1115, 1114, 1113, 1112, 1110, 1109};
        for (int t = 0; t < nthr; t++) {
            tasks[t].tid = t; tasks[t].mode = "sweep";
            tasks[t].target_M = ms[t]; tasks[t].allow_lift = 0;
            tasks[t].wm = 1.0; tasks[t].ws = 0.5; tasks[t].wl = 0.25; tasks[t].wb = 2.5;
            tasks[t].t_start = 0.08; tasks[t].t_end = 0.0002;
            tasks[t].seconds = seconds;
            tasks[t].seed = 2026123300ULL + (uint64_t)ms[t] * 97ULL + (uint64_t)t * 1009ULL;
            tasks[t].init_M = init_M; tasks[t].init_pts = init_pts;
            tasks[t].save_obj = 3; tasks[t].peak_kick_every = 1000;
            snprintf(tasks[t].out_path, sizeof(tasks[t].out_path), "%s/sweep_M%d_joint.txt", out_dir, ms[t]);
        }
    } else if (strcmp(mode, "sweep_max") == 0) {
        int ms[8] = {1117, 1116, 1115, 1114, 1113, 1112, 1110, 1109};
        for (int t = 0; t < nthr; t++) {
            tasks[t].tid = t; tasks[t].mode = "sweep";
            tasks[t].target_M = ms[t]; tasks[t].allow_lift = 0;
            tasks[t].wm = 1.5; tasks[t].ws = 0.8; tasks[t].wl = 0.05; tasks[t].wb = 0.0;
            tasks[t].t_start = 0.05; tasks[t].t_end = 0.0001;
            tasks[t].seconds = seconds;
            tasks[t].seed = 2026123400ULL + (uint64_t)ms[t] * 97ULL + (uint64_t)t * 1009ULL;
            tasks[t].init_M = init_M; tasks[t].init_pts = init_pts;
            tasks[t].save_obj = 0; tasks[t].peak_kick_every = 800;
            snprintf(tasks[t].out_path, sizeof(tasks[t].out_path), "%s/sweep_M%d_max.txt", out_dir, ms[t]);
        }
    } else if (strcmp(mode, "sweep_b1") == 0) {
        int ms[8] = {1117, 1116, 1115, 1114, 1113, 1112, 1110, 1109};
        for (int t = 0; t < nthr; t++) {
            tasks[t].tid = t; tasks[t].mode = "sweep";
            tasks[t].target_M = ms[t]; tasks[t].allow_lift = 0;
            tasks[t].wm = 0.0; tasks[t].ws = 0.0; tasks[t].wl = 0.0; tasks[t].wb = 15.0;
            tasks[t].t_start = 0.06; tasks[t].t_end = 0.0001;
            tasks[t].seconds = seconds;
            tasks[t].seed = 2026123500ULL + (uint64_t)ms[t] * 97ULL + (uint64_t)t * 1009ULL;
            tasks[t].init_M = init_M; tasks[t].init_pts = init_pts;
            tasks[t].save_obj = 2; tasks[t].peak_kick_every = 1500;
            snprintf(tasks[t].out_path, sizeof(tasks[t].out_path), "%s/sweep_M%d_b1.txt", out_dir, ms[t]);
        }
    } else {
        fprintf(stderr, "Unknown mode %s\n", mode); return 1;
    }

    for (int t = 0; t < nthr; t++) pthread_create(&th[t], NULL, worker, &tasks[t]);
    for (int t = 0; t < nthr; t++) pthread_join(th[t], NULL);

    printf("--- Results (%s, %.1fs) ---\n", mode, seconds);
    for (int t = 0; t < nthr; t++) {
        Task *tk = &tasks[t];
        printf("T%d tM=%d M=%d obj=%d max=%.6f L4=%.6f b1=%.6f beta0=%.6f | it=%ld acc=%ld ref=%ld kick=%ld upg=%ld\n",
               tk->tid, tk->target_M, tk->best_M, tk->save_obj,
               tk->best_max, tk->best_l4, tk->best_b1, tk->best_beta0,
               tk->iters, tk->accepts, tk->refreshes, tk->kicks, tk->upgrades);
    }
    return 0;
}
