/*
 * flat7.c — Fast exact-neighborhood + active-Fourier + exact-autocorrelation
 * Simulated Annealing & LNS solver for flat-spectrum independent sets in C_7^7.
 *
 * Graph: C_7^{\boxtimes 7}, N = 7^7 = 823543, closed neighborhood size 3^7 = 2187.
 * Exact independence: max_j lee_7(u_j, v_j) >= 2 for all distinct u, v in I.
 *
 * Compile (temp binary, delete before finish):
 *   clang -O3 -march=native -pthread -o flat7 flat7.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define D 7
#define Q 7
#define N 823543
#define MAX_M 5000
#define MAX_K 1024
#define NBR_SIZE 2187

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const int BASE[D] = {117649, 16807, 2401, 343, 49, 7, 1};
static double COS7[Q], SIN7[Q];
static double FFT_COS[Q][Q], FFT_SIN[Q][Q];
static int SUB_TBL[D][Q][Q];
static int ADD_TBL[D][Q][Q];
static uint8_t COORD[N][D];
static int NEG_IDX[N];

/* Fast PRNG (xoshiro256**) */
static uint64_t rng_s[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_u64(void) {
    uint64_t res = rotl(rng_s[1] * 5, 7) * 9;
    uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return res;
}
static inline double rng_f64(void) { return (rng_u64() >> 11) * (1.0 / 9007199254740992.0); }
static inline int rng_int(int n) { return (int)(rng_u64() % (uint64_t)n); }
static void rng_seed(uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z += 0x9e3779b97f4a7c15ULL;
        uint64_t x = z;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = x ^ (x >> 31);
    }
}

static void init_tables(void) {
    for (int k = 0; k < Q; k++) {
        COS7[k] = cos(-2.0 * M_PI * k / Q);
        SIN7[k] = sin(-2.0 * M_PI * k / Q);
    }
    for (int k = 0; k < Q; k++) {
        for (int j = 0; j < Q; j++) {
            int p = (k * j) % Q;
            FFT_COS[k][j] = COS7[p];
            FFT_SIN[k][j] = SIN7[p];
        }
    }
    for (int d = 0; d < D; d++) {
        for (int a = 0; a < Q; a++) {
            for (int b = 0; b < Q; b++) {
                int diff = a - b; if (diff < 0) diff += Q;
                int sum = a + b; if (sum >= Q) sum -= Q;
                SUB_TBL[d][a][b] = diff * BASE[d];
                ADD_TBL[d][a][b] = sum * BASE[d];
            }
        }
    }
    for (int idx = 0; idx < N; idx++) {
        int t = idx;
        int neg = 0;
        for (int d = D - 1; d >= 0; d--) {
            int c = t % Q;
            t /= Q;
            COORD[idx][d] = (uint8_t)c;
            int nc = c ? (Q - c) : 0;
            neg += nc * BASE[d];
        }
        NEG_IDX[idx] = neg;
    }
}

/* Precomputed 7D FFT buffers */
static double fft_re[N], fft_im[N];

static void dft7_line(double *re, double *im, int stride, int offset) {
    double r[Q], m[Q];
    for (int j = 0; j < Q; j++) {
        int p = offset + j * stride;
        r[j] = re[p];
        m[j] = im[p];
    }
    for (int k = 0; k < Q; k++) {
        double sr = 0.0, si = 0.0;
        const double *ck = FFT_COS[k];
        const double *sk = FFT_SIN[k];
        for (int j = 0; j < Q; j++) {
            sr += r[j] * ck[j] - m[j] * sk[j];
            si += r[j] * sk[j] + m[j] * ck[j];
        }
        int p = offset + k * stride;
        re[p] = sr;
        im[p] = si;
    }
}

/* Optimized real-input 7D DFT using symmetry on first axis and radix-7 butterflies */
static void compute_fft7(const int *verts, int M) {
    memset(fft_re, 0, sizeof(fft_re));
    memset(fft_im, 0, sizeof(fft_im));
    for (int i = 0; i < M; i++) fft_re[verts[i]] = 1.0;

    for (int axis = 0; axis < D; axis++) {
        int stride = BASE[axis];
        int step = stride * Q;
        for (int outer = 0; outer < N; outer += step) {
            for (int inner = 0; inner < stride; inner++) {
                dft7_line(fft_re, fft_im, stride, outer + inner);
            }
        }
    }
}

/* State */
typedef struct {
    int M;
    int verts[MAX_M];
    uint8_t vc[D][MAX_M];      /* SoA coords of verts */
    int pos[N];                /* index in verts, or -1 */
    uint8_t cnt[N];            /* count of verts in closed nbr (max 128) */
    int free_list[N];
    int free_pos[N];           /* index in free_list, or -1 */
    int n_free;

    /* Exact autocorrelation r[d] = #{(u,v) in I^2 : u-v = d}, for d != 0 */
    uint16_t r[N];
    int64_t E_nondc;           /* sum_{d != 0} r[d]^2 */
    int track_r;

    /* Active Fourier modes (conjugate-pair representatives: idx < NEG_IDX[idx]) */
    int K;
    int mode_idx[MAX_K];
    uint8_t mode_c[MAX_K][D];
    double mode_re[MAX_K];
    double mode_im[MAX_K];

    /* Objective parameters */
    double w_max;
    double w_soft;
    double beta;
    double w_l4;
    double w_p;
    double p_exp;
    int use_r;
} State;

static State S;

static void get_nbrs(int u, int out[NBR_SIZE]) {
    int c[D];
    for (int d = 0; d < D; d++) c[d] = COORD[u][d];
    int o[D][3];
    for (int d = 0; d < D; d++) {
        int cm = (c[d] == 0 ? Q - 1 : c[d] - 1);
        int cp = (c[d] == Q - 1 ? 0 : c[d] + 1);
        o[d][0] = cm * BASE[d];
        o[d][1] = c[d] * BASE[d];
        o[d][2] = cp * BASE[d];
    }
    int k = 0;
    for (int i0 = 0; i0 < 3; i0++) {
        int s0 = o[0][i0];
        for (int i1 = 0; i1 < 3; i1++) {
            int s1 = s0 + o[1][i1];
            for (int i2 = 0; i2 < 3; i2++) {
                int s2 = s1 + o[2][i2];
                for (int i3 = 0; i3 < 3; i3++) {
                    int s3 = s2 + o[3][i3];
                    for (int i4 = 0; i4 < 3; i4++) {
                        int s4 = s3 + o[4][i4];
                        for (int i5 = 0; i5 < 3; i5++) {
                            int s5 = s4 + o[5][i5];
                            out[k++] = s5 + o[6][0];
                            out[k++] = s5 + o[6][1];
                            out[k++] = s5 + o[6][2];
                        }
                    }
                }
            }
        }
    }
}

static inline void free_add(int v) {
    if (S.free_pos[v] >= 0) return;
    S.free_pos[v] = S.n_free;
    S.free_list[S.n_free++] = v;
}
static inline void free_del(int v) {
    int p = S.free_pos[v];
    if (p < 0) return;
    int last = S.free_list[--S.n_free];
    S.free_list[p] = last;
    S.free_pos[last] = p;
    S.free_pos[v] = -1;
}

static inline void mode_delta_add(int v, int sign) {
    const uint8_t *cv = COORD[v];
    for (int k = 0; k < S.K; k++) {
        const uint8_t *mc = S.mode_c[k];
        int s = mc[0]*cv[0] + mc[1]*cv[1] + mc[2]*cv[2] + mc[3]*cv[3]
              + mc[4]*cv[4] + mc[5]*cv[5] + mc[6]*cv[6];
        s %= Q;
        S.mode_re[k] += sign * COS7[s];
        S.mode_im[k] += sign * SIN7[s];
    }
}

static inline void r_add_vertex(int v) {
    const uint8_t *cv = COORD[v];
    const int *t0 = SUB_TBL[0][cv[0]];
    const int *t1 = SUB_TBL[1][cv[1]];
    const int *t2 = SUB_TBL[2][cv[2]];
    const int *t3 = SUB_TBL[3][cv[3]];
    const int *t4 = SUB_TBL[4][cv[4]];
    const int *t5 = SUB_TBL[5][cv[5]];
    const int *t6 = SUB_TBL[6][cv[6]];
    int64_t de = 0;
    for (int i = 0; i < S.M; i++) {
        int x = S.verts[i];
        if (x == v) continue;
        int d = t0[S.vc[0][i]] + t1[S.vc[1][i]] + t2[S.vc[2][i]] + t3[S.vc[3][i]]
              + t4[S.vc[4][i]] + t5[S.vc[5][i]] + t6[S.vc[6][i]];
        int nd = NEG_IDX[d];
        uint16_t c = S.r[d];
        de += (int64_t)(2 * c + 1) * 2;
        S.r[d] = (uint16_t)(c + 1);
        S.r[nd] = (uint16_t)(c + 1);
    }
    S.E_nondc += de;
}

static inline void r_del_vertex(int v) {
    const uint8_t *cv = COORD[v];
    const int *t0 = SUB_TBL[0][cv[0]];
    const int *t1 = SUB_TBL[1][cv[1]];
    const int *t2 = SUB_TBL[2][cv[2]];
    const int *t3 = SUB_TBL[3][cv[3]];
    const int *t4 = SUB_TBL[4][cv[4]];
    const int *t5 = SUB_TBL[5][cv[5]];
    const int *t6 = SUB_TBL[6][cv[6]];
    int64_t de = 0;
    for (int i = 0; i < S.M; i++) {
        int x = S.verts[i];
        if (x == v) continue;
        int d = t0[S.vc[0][i]] + t1[S.vc[1][i]] + t2[S.vc[2][i]] + t3[S.vc[3][i]]
              + t4[S.vc[4][i]] + t5[S.vc[5][i]] + t6[S.vc[6][i]];
        int nd = NEG_IDX[d];
        uint16_t c = S.r[d];
        de += (int64_t)(1 - 2 * c) * 2;
        S.r[d] = (uint16_t)(c - 1);
        S.r[nd] = (uint16_t)(c - 1);
    }
    S.E_nondc += de;
}

static void add_vertex(int v) {
    int nbrs[NBR_SIZE];
    get_nbrs(v, nbrs);
    if (S.track_r) r_add_vertex(v);
    int idx = S.M++;
    S.verts[idx] = v;
    for (int d = 0; d < D; d++) S.vc[d][idx] = COORD[v][d];
    S.pos[v] = idx;
    for (int k = 0; k < NBR_SIZE; k++) {
        int w = nbrs[k];
        if (S.cnt[w] == 0) free_del(w);
        S.cnt[w]++;
    }
    mode_delta_add(v, +1);
}

static void del_vertex(int v) {
    int p = S.pos[v];
    int last_idx = --S.M;
    int last_v = S.verts[last_idx];
    S.verts[p] = last_v;
    for (int d = 0; d < D; d++) S.vc[d][p] = S.vc[d][last_idx];
    S.pos[last_v] = p;
    S.pos[v] = -1;
    if (S.track_r) r_del_vertex(v);
    int nbrs[NBR_SIZE];
    get_nbrs(v, nbrs);
    for (int k = 0; k < NBR_SIZE; k++) {
        int w = nbrs[k];
        S.cnt[w]--;
        if (S.cnt[w] == 0) free_add(w);
    }
    mode_delta_add(v, -1);
}

/* Refresh active top-K modes from exact 7D FFT; returns exact max and L4_nondc */
typedef struct {
    int idx;
    double p2;
} ModePair;

static int cmp_mode_desc(const void *a, const void *b) {
    double da = ((const ModePair*)a)->p2;
    double db = ((const ModePair*)b)->p2;
    return (db > da) - (db < da);
}

static void refresh_modes_exact(int K, double *out_max, double *out_l4, int *out_top_idx) {
    compute_fft7(S.verts, S.M);
    double invM = 1.0 / (double)S.M;
    double invM2 = invM * invM;
    double sum_p2 = 0.0;
    double sum_p4 = 0.0;
    double max_p2 = 0.0;
    int top_idx = 1;

    static ModePair pairs[(N - 1) / 2];
    int np = 0;
    for (int idx = 1; idx < N; idx++) {
        double p2 = (fft_re[idx] * fft_re[idx] + fft_im[idx] * fft_im[idx]) * invM2;
        sum_p2 += p2;
        sum_p4 += p2 * p2;
        if (p2 > max_p2) { max_p2 = p2; top_idx = idx; }
        if (idx < NEG_IDX[idx]) {
            pairs[np].idx = idx;
            pairs[np].p2 = p2;
            np++;
        }
    }
    double parseval_err = fabs((sum_p2 + 1.0) - (double)N * invM);
    if (parseval_err > 1e-6) {
        fprintf(stderr, "FATAL: Parseval error %.3e (M=%d)\n", parseval_err, S.M);
        exit(2);
    }
    /* Partial sort: pick top K using qsort on candidates > threshold or full qsort */
    /* Actually np = 411771; fast partial partition to avoid sorting everything */
    int target_k = K < np ? K : np;
    double thresh = max_p2 * 0.15;
    static ModePair top_buf[N / 2];
    int nb = 0;
    while (nb < target_k && thresh >= 0.0) {
        nb = 0;
        for (int i = 0; i < np; i++) {
            if (pairs[i].p2 >= thresh) top_buf[nb++] = pairs[i];
        }
        if (nb < target_k) {
            if (thresh < 1e-6) {
                memcpy(top_buf, pairs, (size_t)np * sizeof(ModePair));
                nb = np;
                break;
            }
            thresh *= 0.5;
        }
    }
    qsort(top_buf, (size_t)nb, sizeof(ModePair), cmp_mode_desc);
    S.K = target_k;
    for (int k = 0; k < S.K; k++) {
        int idx = top_buf[k].idx;
        S.mode_idx[k] = idx;
        for (int d = 0; d < D; d++) S.mode_c[k][d] = COORD[idx][d];
        S.mode_re[k] = fft_re[idx];
        S.mode_im[k] = fft_im[idx];
    }
    if (out_max) *out_max = sqrt(max_p2);
    if (out_l4) *out_l4 = sum_p4;
    if (out_top_idx) *out_top_idx = top_idx;
}

static void rebuild_r(void) {
    memset(S.r, 0, sizeof(S.r));
    for (int i = 0; i < S.M; i++) {
        int u = S.verts[i];
        const int *t0 = SUB_TBL[0][S.vc[0][i]];
        const int *t1 = SUB_TBL[1][S.vc[1][i]];
        const int *t2 = SUB_TBL[2][S.vc[2][i]];
        const int *t3 = SUB_TBL[3][S.vc[3][i]];
        const int *t4 = SUB_TBL[4][S.vc[4][i]];
        const int *t5 = SUB_TBL[5][S.vc[5][i]];
        const int *t6 = SUB_TBL[6][S.vc[6][i]];
        for (int j = i + 1; j < S.M; j++) {
            int d = t0[S.vc[0][j]] + t1[S.vc[1][j]] + t2[S.vc[2][j]] + t3[S.vc[3][j]]
                  + t4[S.vc[4][j]] + t5[S.vc[5][j]] + t6[S.vc[6][j]];
            S.r[d]++;
            S.r[NEG_IDX[d]]++;
        }
        (void)u;
    }
    int64_t e = 0;
    for (int d = 1; d < N; d++) {
        int64_t c = S.r[d];
        e += c * c;
    }
    S.E_nondc = e;
}

static void state_clear(void) {
    S.M = 0;
    S.K = 0;
    S.E_nondc = 0;
    S.track_r = 0;
    memset(S.pos, 0xff, sizeof(S.pos));
    memset(S.cnt, 0, sizeof(S.cnt));
    S.n_free = N;
    for (int i = 0; i < N; i++) {
        S.free_list[i] = i;
        S.free_pos[i] = i;
    }
}

static int verify_exact(void) {
    int seen[MAX_M];
    if (S.M < 0 || S.M > MAX_M) return -1;
    for (int i = 0; i < S.M; i++) {
        int u = S.verts[i];
        if (u < 0 || u >= N) return -2;
        seen[i] = u;
    }
    for (int i = 0; i < S.M; i++) {
        const uint8_t *cu = COORD[seen[i]];
        for (int j = i + 1; j < S.M; j++) {
            const uint8_t *cv = COORD[seen[j]];
            int ok = 0;
            for (int d = 0; d < D; d++) {
                int diff = abs((int)cu[d] - (int)cv[d]);
                if (diff > 3) diff = 7 - diff;
                if (diff >= 2) { ok = 1; break; }
            }
            if (!ok) return -3;
        }
    }
    return 0;
}

static int load_witness(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "Cannot open %s\n", path); return -1; }
    state_clear();
    char line[256];
    while (fgets(line, sizeof(line), f)) {
        char *p = line;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0' || *p == '\n' || *p == '#') continue;
        int c[D];
        if (sscanf(p, "%d %d %d %d %d %d %d", &c[0], &c[1], &c[2], &c[3], &c[4], &c[5], &c[6]) != D) continue;
        int idx = 0;
        for (int d = 0; d < D; d++) idx = idx * Q + c[d];
        if (S.cnt[idx] != 0) { fprintf(stderr, "Conflict loading %s at %d\n", path, idx); fclose(f); return -2; }
        add_vertex(idx);
    }
    fclose(f);
    return S.M;
}

static void save_witness(const char *path, const int *verts, int M) {
    FILE *f = fopen(path, "w");
    if (!f) { fprintf(stderr, "Cannot write %s\n", path); return; }
    for (int i = 0; i < M; i++) {
        const uint8_t *c = COORD[verts[i]];
        fprintf(f, "%d %d %d %d %d %d %d\n", c[0], c[1], c[2], c[3], c[4], c[5], c[6]);
    }
    fclose(f);
}

static inline double compute_energy(void) {
    double invM = 1.0 / (double)S.M;
    double invM2 = invM * invM;
    double max_a = 0.0;
    double lp = 0.0;
    double mags[MAX_K];
    for (int k = 0; k < S.K; k++) {
        double a = sqrt(S.mode_re[k] * S.mode_re[k] + S.mode_im[k] * S.mode_im[k]) * invM;
        mags[k] = a;
        if (a > max_a) max_a = a;
        if (S.w_p > 0.0) lp += 2.0 * pow(a, S.p_exp);
    }
    double lsoft = max_a;
    if (S.w_soft > 0.0 && S.K > 0) {
        double sum_e = 0.0;
        for (int k = 0; k < S.K; k++) {
            double x = S.beta * (mags[k] - max_a);
            if (x > -40.0) sum_e += 2.0 * exp(x);
        }
        lsoft = max_a + log(sum_e) / S.beta;
    }
    double l4 = 0.0;
    if (S.track_r && S.w_l4 > 0.0) {
        double total_e = (double)S.E_nondc + (double)S.M * (double)S.M;
        l4 = ((double)N * total_e) * invM2 * invM2 - 1.0;
    }
    return S.w_max * max_a + S.w_soft * lsoft + S.w_l4 * l4 + S.w_p * lp;
}

/* Fast active-mode-only energy evaluation for candidate swap (u removed, w added) */
static inline double eval_active_swap(int u, int w, int M) {
    double invM = 1.0 / (double)M;
    const uint8_t *cu = COORD[u];
    const uint8_t *cw = COORD[w];
    double max_a = 0.0;
    double lp = 0.0;
    double mags[MAX_K];
    for (int k = 0; k < S.K; k++) {
        const uint8_t *mc = S.mode_c[k];
        int su = (mc[0]*cu[0] + mc[1]*cu[1] + mc[2]*cu[2] + mc[3]*cu[3]
                + mc[4]*cu[4] + mc[5]*cu[5] + mc[6]*cu[6]) % Q;
        int sw = (mc[0]*cw[0] + mc[1]*cw[1] + mc[2]*cw[2] + mc[3]*cw[3]
                + mc[4]*cw[4] + mc[5]*cw[5] + mc[6]*cw[6]) % Q;
        double nr = S.mode_re[k] - COS7[su] + COS7[sw];
        double ni = S.mode_im[k] - SIN7[su] + SIN7[sw];
        double a = sqrt(nr * nr + ni * ni) * invM;
        mags[k] = a;
        if (a > max_a) max_a = a;
        if (S.w_p > 0.0) lp += 2.0 * pow(a, S.p_exp);
    }
    double lsoft = max_a;
    if (S.w_soft > 0.0 && S.K > 0) {
        double sum_e = 0.0;
        for (int k = 0; k < S.K; k++) {
            double x = S.beta * (mags[k] - max_a);
            if (x > -40.0) sum_e += 2.0 * exp(x);
        }
        lsoft = max_a + log(sum_e) / S.beta;
    }
    return S.w_max * max_a + S.w_soft * lsoft + S.w_p * lp;
}

/* Fast active-mode-only evaluation for removing u */
static inline double eval_active_del(int u) {
    int M = S.M - 1;
    double invM = 1.0 / (double)M;
    const uint8_t *cu = COORD[u];
    double max_a = 0.0, lp = 0.0;
    double mags[MAX_K];
    for (int k = 0; k < S.K; k++) {
        const uint8_t *mc = S.mode_c[k];
        int su = (mc[0]*cu[0] + mc[1]*cu[1] + mc[2]*cu[2] + mc[3]*cu[3]
                + mc[4]*cu[4] + mc[5]*cu[5] + mc[6]*cu[6]) % Q;
        double nr = S.mode_re[k] - COS7[su];
        double ni = S.mode_im[k] - SIN7[su];
        double a = sqrt(nr * nr + ni * ni) * invM;
        mags[k] = a;
        if (a > max_a) max_a = a;
        if (S.w_p > 0.0) lp += 2.0 * pow(a, S.p_exp);
    }
    double lsoft = max_a;
    if (S.w_soft > 0.0 && S.K > 0) {
        double sum_e = 0.0;
        for (int k = 0; k < S.K; k++) {
            double x = S.beta * (mags[k] - max_a);
            if (x > -40.0) sum_e += 2.0 * exp(x);
        }
        lsoft = max_a + log(sum_e) / S.beta;
    }
    return S.w_max * max_a + S.w_soft * lsoft + S.w_p * lp;
}

/* Fast active-mode-only evaluation for adding w */
static inline double eval_active_add(int w) {
    int M = S.M + 1;
    double invM = 1.0 / (double)M;
    const uint8_t *cw = COORD[w];
    double max_a = 0.0, lp = 0.0;
    double mags[MAX_K];
    for (int k = 0; k < S.K; k++) {
        const uint8_t *mc = S.mode_c[k];
        int sw = (mc[0]*cw[0] + mc[1]*cw[1] + mc[2]*cw[2] + mc[3]*cw[3]
                + mc[4]*cw[4] + mc[5]*cw[5] + mc[6]*cw[6]) % Q;
        double nr = S.mode_re[k] + COS7[sw];
        double ni = S.mode_im[k] + SIN7[sw];
        double a = sqrt(nr * nr + ni * ni) * invM;
        mags[k] = a;
        if (a > max_a) max_a = a;
        if (S.w_p > 0.0) lp += 2.0 * pow(a, S.p_exp);
    }
    double lsoft = max_a;
    if (S.w_soft > 0.0 && S.K > 0) {
        double sum_e = 0.0;
        for (int k = 0; k < S.K; k++) {
            double x = S.beta * (mags[k] - max_a);
            if (x > -40.0) sum_e += 2.0 * exp(x);
        }
        lsoft = max_a + log(sum_e) / S.beta;
    }
    return S.w_max * max_a + S.w_soft * lsoft + S.w_p * lp;
}

static void find_1free_nbrs(int u, int *out, int *nout, int max_out) {
    int nbrs[NBR_SIZE];
    get_nbrs(u, nbrs);
    int n = 0;
    for (int k = 0; k < NBR_SIZE; k++) {
        int w = nbrs[k];
        if (w != u && S.cnt[w] == 1) {
            out[n++] = w;
            if (n >= max_out) break;
        }
    }
    *nout = n;
}

static inline int is_non_adj(int a, int b) {
    const uint8_t *ca = COORD[a];
    const uint8_t *cb = COORD[b];
    for (int d = 0; d < D; d++) {
        int diff = abs((int)ca[d] - (int)cb[d]);
        if (diff > 3) diff = 7 - diff;
        if (diff >= 2) return 1;
    }
    return 0;
}

static void greedily_fill_best(int max_sample) {
    while (S.n_free > 0) {
        int ncand = S.n_free < max_sample ? S.n_free : max_sample;
        int best_w = -1;
        double best_e = 1e30;
        if (S.K > 0) {
            for (int t = 0; t < ncand; t++) {
                int w = (ncand == S.n_free) ? S.free_list[t] : S.free_list[rng_int(S.n_free)];
                double e = eval_active_add(w);
                if (e < best_e) { best_e = e; best_w = w; }
            }
        } else {
            best_w = S.free_list[rng_int(S.n_free)];
        }
        add_vertex(best_w);
    }
}

/* Compute exact change in E_nondc if u is replaced by w (does not keep modifications) */
static inline int64_t exact_delta_E_swap(int u, int w) {
    const uint8_t *cu = COORD[u];
    const uint8_t *cw = COORD[w];
    const int *tu0 = SUB_TBL[0][cu[0]], *tu1 = SUB_TBL[1][cu[1]], *tu2 = SUB_TBL[2][cu[2]];
    const int *tu3 = SUB_TBL[3][cu[3]], *tu4 = SUB_TBL[4][cu[4]], *tu5 = SUB_TBL[5][cu[5]], *tu6 = SUB_TBL[6][cu[6]];
    const int *tw0 = SUB_TBL[0][cw[0]], *tw1 = SUB_TBL[1][cw[1]], *tw2 = SUB_TBL[2][cw[2]];
    const int *tw3 = SUB_TBL[3][cw[3]], *tw4 = SUB_TBL[4][cw[4]], *tw5 = SUB_TBL[5][cw[5]], *tw6 = SUB_TBL[6][cw[6]];
    int64_t de = 0;
    /* Temporarily decrement u contributions */
    for (int i = 0; i < S.M; i++) {
        int x = S.verts[i];
        if (x == u) continue;
        int d = tu0[S.vc[0][i]] + tu1[S.vc[1][i]] + tu2[S.vc[2][i]] + tu3[S.vc[3][i]]
              + tu4[S.vc[4][i]] + tu5[S.vc[5][i]] + tu6[S.vc[6][i]];
        int nd = NEG_IDX[d];
        uint16_t c = S.r[d];
        de += (int64_t)(1 - 2 * c) * 2;
        S.r[d] = (uint16_t)(c - 1);
        S.r[nd] = (uint16_t)(c - 1);
    }
    /* Compute w contributions */
    for (int i = 0; i < S.M; i++) {
        int x = S.verts[i];
        if (x == u) continue;
        int d = tw0[S.vc[0][i]] + tw1[S.vc[1][i]] + tw2[S.vc[2][i]] + tw3[S.vc[3][i]]
              + tw4[S.vc[4][i]] + tw5[S.vc[5][i]] + tw6[S.vc[6][i]];
        int nd = NEG_IDX[d];
        uint16_t c = S.r[d];
        de += (int64_t)(2 * c + 1) * 2;
        S.r[d] = (uint16_t)(c + 1);
        S.r[nd] = (uint16_t)(c + 1);
    }
    /* Restore r */
    for (int i = 0; i < S.M; i++) {
        int x = S.verts[i];
        if (x == u) continue;
        int dw = tw0[S.vc[0][i]] + tw1[S.vc[1][i]] + tw2[S.vc[2][i]] + tw3[S.vc[3][i]]
               + tw4[S.vc[4][i]] + tw5[S.vc[5][i]] + tw6[S.vc[6][i]];
        S.r[dw]--; S.r[NEG_IDX[dw]]--;
        int du = tu0[S.vc[0][i]] + tu1[S.vc[1][i]] + tu2[S.vc[2][i]] + tu3[S.vc[3][i]]
               + tu4[S.vc[4][i]] + tu5[S.vc[5][i]] + tu6[S.vc[6][i]];
        S.r[du]++; S.r[NEG_IDX[du]]++;
    }
    return de;
}

static void run_sa(
    const char *in_path,
    const char *out_prefix,
    int M_target,
    int M_slack,
    int steps,
    int K_active,
    int refresh_every,
    double T_start,
    double T_end,
    double w_max,
    double w_soft,
    double beta,
    double w_l4,
    double w_p,
    double p_exp,
    int lns_every,
    int lns_k,
    int kick_del,
    int scramble_swaps,
    uint64_t seed,
    int save_mode /* 0=min_max, 1=min_l4, 2=joint */
) {
    rng_seed(seed);
    S.w_max = w_max;
    S.w_soft = w_soft;
    S.beta = beta;
    S.w_l4 = w_l4;
    S.w_p = w_p;
    S.p_exp = p_exp;
    S.use_r = (w_l4 > 0.0);

    if (in_path && strcmp(in_path, "SCRATCH") != 0) {
        if (load_witness(in_path) < 0) return;
    } else {
        state_clear();
        greedily_fill_best(32);
    }

    if (kick_del > 0) {
        int nd = kick_del < S.M ? kick_del : S.M;
        for (int i = 0; i < nd; i++) {
            int u = S.verts[rng_int(S.M)];
            del_vertex(u);
        }
        if (scramble_swaps > 0) {
            int sc_cands[64];
            for (int s = 0; s < scramble_swaps; s++) {
                if (S.n_free > 0 && rng_f64() < 0.35) {
                    add_vertex(S.free_list[rng_int(S.n_free)]);
                    continue;
                }
                int u = S.verts[rng_int(S.M)];
                int nc = 0;
                find_1free_nbrs(u, sc_cands, &nc, 64);
                if (nc > 0) {
                    del_vertex(u);
                    add_vertex(sc_cands[rng_int(nc)]);
                }
            }
        }
        greedily_fill_best(64);
    } else if (scramble_swaps > 0) {
        int sc_cands[64];
        for (int s = 0; s < scramble_swaps; s++) {
            int u = S.verts[rng_int(S.M)];
            int nc = 0;
            find_1free_nbrs(u, sc_cands, &nc, 64);
            if (nc > 0) {
                del_vertex(u);
                add_vertex(sc_cands[rng_int(nc)]);
            }
        }
    }

    if (S.use_r) {
        S.track_r = 1;
        rebuild_r();
    }

    double exact_max = 0.0, exact_l4 = 0.0;
    int top_idx = 1;
    refresh_modes_exact(K_active, &exact_max, &exact_l4, &top_idx);

    double best_score = 1e30;
    double best_max = 1e30, best_l4 = 1e30;
    double best_l4_only = 1e30, best_l4_max = 1e30;
    int best_M = 0, best_l4_M = 0;
    static int best_verts[MAX_M];
    static int best_l4_verts[MAX_M];

    if (S.M >= M_target) {
        best_max = exact_max; best_l4 = exact_l4; best_M = S.M;
        best_score = (save_mode == 0) ? exact_max : (save_mode == 1 ? exact_l4 : (exact_max + 0.15 * exact_l4));
        memcpy(best_verts, S.verts, (size_t)S.M * sizeof(int));
        best_l4_only = exact_l4; best_l4_max = exact_max; best_l4_M = S.M;
        memcpy(best_l4_verts, S.verts, (size_t)S.M * sizeof(int));
        fprintf(stderr, "[init] M=%d max=%.6f L4=%.6f K=%d\n", S.M, exact_max, exact_l4, S.K);
    } else {
        fprintf(stderr, "[init] M=%d (< target %d) max=%.6f L4=%.6f K=%d\n", S.M, M_target, exact_max, exact_l4, S.K);
    }

    int accepted = 0;
    int since_refresh = 0;
    int M_floor = M_target - M_slack;
    if (M_floor < 10) M_floor = 10;

    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);
    int cands[64];

    for (int step = 1; step <= steps; step++) {
        double frac = (double)step / (double)steps;
        double temp = T_start * pow(T_end / T_start, frac);

        /* Always try to grow if free vertices exist */
        if (S.n_free > 0 && rng_f64() < 0.85) {
            int ncand = S.n_free < 16 ? S.n_free : 16;
            int best_w = S.free_list[rng_int(S.n_free)];
            double best_ae = 1e30;
            for (int t = 0; t < ncand; t++) {
                int w = S.free_list[rng_int(S.n_free)];
                double ae = eval_active_add(w);
                if (ae < best_ae) { best_ae = ae; best_w = w; }
            }
            add_vertex(best_w);
            accepted++;
            since_refresh++;
            continue;
        }

        /* Periodic targeted LNS ruin-and-recreate */
        if (lns_every > 0 && (step % lns_every) == 0 && S.M >= M_target - M_slack) {
            static int backup_v[MAX_M];
            int backup_M = S.M;
            memcpy(backup_v, S.verts, (size_t)S.M * sizeof(int));

            double cur_e = compute_energy();
            int k_rem = 1 + rng_int(lns_k);
            if (k_rem > S.M - 10) k_rem = S.M - 10;

            /* Bias removal 50% targeted at top mode, 50% random */
            int targeted = (S.K > 0 && rng_f64() < 0.65);
            if (targeted) {
                int mk = rng_int(S.K < 5 ? S.K : 5);
                const uint8_t *mc = S.mode_c[mk];
                double mr = S.mode_re[mk], mi = S.mode_im[mk];
                double norm = sqrt(mr * mr + mi * mi);
                if (norm < 1e-9) targeted = 0;
                else {
                    mr /= norm; mi /= norm;
                    for (int r = 0; r < k_rem; r++) {
                        int pick = S.verts[rng_int(S.M)];
                        double bp = -1e30;
                        for (int t = 0; t < 12; t++) {
                            int cand = S.verts[rng_int(S.M)];
                            const uint8_t *cv = COORD[cand];
                            int s = (mc[0]*cv[0] + mc[1]*cv[1] + mc[2]*cv[2] + mc[3]*cv[3]
                                   + mc[4]*cv[4] + mc[5]*cv[5] + mc[6]*cv[6]) % Q;
                            double pr = mr * COS7[s] + mi * SIN7[s];
                            if (pr > bp) { bp = pr; pick = cand; }
                        }
                        del_vertex(pick);
                    }
                }
            }
            if (!targeted) {
                for (int r = 0; r < k_rem; r++) {
                    del_vertex(S.verts[rng_int(S.M)]);
                }
            }

            greedily_fill_best(32);

            double new_e = compute_energy();
            double size_pen = 0.0;
            if (S.M < M_target) size_pen = 0.05 * (double)(M_target - S.M);
            int accept_lns = 0;
            if (S.M >= M_floor) {
                double dE = (new_e + size_pen) - (cur_e + (backup_M < M_target ? 0.05*(M_target - backup_M) : 0.0));
                if (S.M > backup_M && S.M <= M_target) accept_lns = 1;
                else if (dE <= 0.0 || rng_f64() < exp(-dE / (temp * 1.5))) accept_lns = 1;
            }
            if (accept_lns) {
                accepted++;
                since_refresh += k_rem;
            } else {
                /* Restore backup */
                int tr = S.track_r;
                state_clear();
                for (int i = 0; i < backup_M; i++) add_vertex(backup_v[i]);
                S.track_r = tr;
                if (S.track_r) rebuild_r();
                refresh_modes_exact(K_active, &exact_max, &exact_l4, &top_idx);
                since_refresh = 0;
            }
        } else if (M_slack > 0 && S.M > M_floor && rng_f64() < 0.03) {
            /* Occasional single deletion to create free holes */
            int pick = S.verts[rng_int(S.M)];
            double best_de = eval_active_del(pick);
            for (int t = 0; t < 4; t++) {
                int cand = S.verts[rng_int(S.M)];
                double de = eval_active_del(cand);
                if (de < best_de) { best_de = de; pick = cand; }
            }
            del_vertex(pick);
            accepted++;
            since_refresh++;
        } else {
            /* Primary move: fast 1<->1 swap (with automatic (1,2) expansion if M < M_target) */
            int u = S.verts[rng_int(S.M)];
            int nc = 0;
            find_1free_nbrs(u, cands, &nc, 64);
            if (nc == 0) continue;

            if (S.M < M_target && nc >= 2) {
                int w1 = -1, w2 = -1;
                for (int a = 0; a < nc && w1 < 0; a++) {
                    for (int b = a + 1; b < nc; b++) {
                        if (is_non_adj(cands[a], cands[b])) {
                            w1 = cands[a]; w2 = cands[b]; break;
                        }
                    }
                }
                if (w1 >= 0) {
                    del_vertex(u);
                    add_vertex(w1);
                    add_vertex(w2);
                    accepted++;
                    since_refresh++;
                    continue;
                }
            }

            double cur_e = compute_energy();
            int best_w = cands[0];
            double best_ae = 1e30;

            if (nc == 1) {
                best_w = cands[0];
                best_ae = eval_active_swap(u, best_w, S.M);
            } else {
                for (int j = 0; j < nc; j++) {
                    double ae = eval_active_swap(u, cands[j], S.M);
                    if (ae < best_ae) { best_ae = ae; best_w = cands[j]; }
                }
            }

            double new_e = best_ae;
            if (S.track_r && S.w_l4 > 0.0) {
                /* Pre-filter using active energy before paying O(M) autocorrelation check */
                double invM = 1.0 / (double)S.M;
                double invM2 = invM * invM;
                double cur_l4 = ((double)N * ((double)S.E_nondc + (double)S.M * S.M)) * invM2 * invM2 - 1.0;
                double optim_bound = (best_ae - (cur_e - S.w_l4 * cur_l4));
                /* Always compute exact delta_E if plausible */
                if (optim_bound < 15.0 * temp + 0.08) {
                    int64_t de_r = exact_delta_E_swap(u, best_w);
                    double new_l4 = ((double)N * ((double)(S.E_nondc + de_r) + (double)S.M * S.M)) * invM2 * invM2 - 1.0;
                    new_e = best_ae + S.w_l4 * new_l4;
                } else {
                    continue;
                }
            }

            double dE = new_e - cur_e;
            if (dE <= 0.0 || rng_f64() < exp(-dE / temp)) {
                del_vertex(u);
                add_vertex(best_w);
                accepted++;
                since_refresh++;
            }
        }

        if (since_refresh >= refresh_every || step == steps) {
            refresh_modes_exact(K_active, &exact_max, &exact_l4, &top_idx);
            since_refresh = 0;

            if (S.M >= M_target) {
                double sc = (save_mode == 0) ? exact_max : (save_mode == 1 ? exact_l4 : (exact_max + 0.15 * exact_l4));
                if (sc < best_score - 1e-9 || (S.M > best_M && sc <= best_score + 0.005)) {
                    best_score = sc;
                    best_max = exact_max;
                    best_l4 = exact_l4;
                    best_M = S.M;
                    memcpy(best_verts, S.verts, (size_t)S.M * sizeof(int));
                    char fn[512];
                    snprintf(fn, sizeof(fn), "%s_best.txt", out_prefix);
                    save_witness(fn, best_verts, best_M);
                    clock_gettime(CLOCK_MONOTONIC, &ts1);
                    double el = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);
                    fprintf(stderr, "[%.1fs step=%d acc=%d] NEW BEST M=%d max=%.6f L4=%.6f T=%.6f\n",
                            el, step, accepted, best_M, best_max, best_l4, temp);
                }
                if (exact_l4 < best_l4_only - 1e-9) {
                    best_l4_only = exact_l4;
                    best_l4_max = exact_max;
                    best_l4_M = S.M;
                    memcpy(best_l4_verts, S.verts, (size_t)S.M * sizeof(int));
                    char fn[512];
                    snprintf(fn, sizeof(fn), "%s_bestl4.txt", out_prefix);
                    save_witness(fn, best_l4_verts, best_l4_M);
                }
            }

            if ((step % (steps / 5 > 0 ? steps / 5 : 1)) == 0) {
                clock_gettime(CLOCK_MONOTONIC, &ts1);
                double el = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);
                fprintf(stderr, "[%.1fs step=%d/%d acc=%d] cur M=%d max=%.6f L4=%.6f | best M=%d max=%.6f L4=%.6f | bL4 M=%d max=%.6f L4=%.6f\n",
                        el, step, steps, accepted, S.M, exact_max, exact_l4, best_M, best_max, best_l4, best_l4_M, best_l4_max, best_l4_only);
            }
        }
    }

    /* Final exact verification of best */
    if (best_M > 0) {
        state_clear();
        for (int i = 0; i < best_M; i++) add_vertex(best_verts[i]);
        int vres = verify_exact();
        refresh_modes_exact(64, &exact_max, &exact_l4, &top_idx);
        printf("RESULT prefix=%s M=%d verify=%d max=%.9f L4=%.9f\n",
               out_prefix, best_M, vres, exact_max, exact_l4);
    }
    if (best_l4_M > 0) {
        state_clear();
        for (int i = 0; i < best_l4_M; i++) add_vertex(best_l4_verts[i]);
        int vres = verify_exact();
        refresh_modes_exact(64, &exact_max, &exact_l4, &top_idx);
        printf("RESULT_L4 prefix=%s M=%d verify=%d max=%.9f L4=%.9f\n",
               out_prefix, best_l4_M, vres, exact_max, exact_l4);
    }
    if (best_M == 0 && best_l4_M == 0) {
        printf("RESULT prefix=%s M=0 verify=-1 max=999 L4=999\n", out_prefix);
    }
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <in_file|SCRATCH> <out_prefix> [key=val ...]\n", argv[0]);
        return 1;
    }
    const char *in_path = argv[1];
    const char *out_prefix = argv[2];
    int M_target = 3500;
    int M_slack = 0;
    int steps = 200000;
    int K_active = 256;
    int refresh_every = 25;
    double T_start = 0.02;
    double T_end = 0.0005;
    double w_max = 1.0;
    double w_soft = 0.0;
    double beta = 30.0;
    double w_l4 = 0.0;
    double w_p = 0.0;
    double p_exp = 6.0;
    int lns_every = 0;
    int lns_k = 10;
    int kick_del = 0;
    int scramble_swaps = 0;
    uint64_t seed = 42;
    int save_mode = 0;

    for (int i = 3; i < argc; i++) {
        if (sscanf(argv[i], "M=%d", &M_target) == 1) continue;
        if (sscanf(argv[i], "slack=%d", &M_slack) == 1) continue;
        if (sscanf(argv[i], "steps=%d", &steps) == 1) continue;
        if (sscanf(argv[i], "K=%d", &K_active) == 1) continue;
        if (sscanf(argv[i], "ref=%d", &refresh_every) == 1) continue;
        if (sscanf(argv[i], "T0=%lf", &T_start) == 1) continue;
        if (sscanf(argv[i], "T1=%lf", &T_end) == 1) continue;
        if (sscanf(argv[i], "wmax=%lf", &w_max) == 1) continue;
        if (sscanf(argv[i], "wsoft=%lf", &w_soft) == 1) continue;
        if (sscanf(argv[i], "beta=%lf", &beta) == 1) continue;
        if (sscanf(argv[i], "wl4=%lf", &w_l4) == 1) continue;
        if (sscanf(argv[i], "wp=%lf", &w_p) == 1) continue;
        if (sscanf(argv[i], "p=%lf", &p_exp) == 1) continue;
        if (sscanf(argv[i], "lns=%d", &lns_every) == 1) continue;
        if (sscanf(argv[i], "lnsk=%d", &lns_k) == 1) continue;
        if (sscanf(argv[i], "kick=%d", &kick_del) == 1) continue;
        if (sscanf(argv[i], "scramble=%d", &scramble_swaps) == 1) continue;
        if (sscanf(argv[i], "seed=%llu", (unsigned long long*)&seed) == 1) continue;
        if (sscanf(argv[i], "save=%d", &save_mode) == 1) continue;
        fprintf(stderr, "Unknown arg: %s\n", argv[i]);
        return 1;
    }

    init_tables();
    run_sa(in_path, out_prefix, M_target, M_slack, steps, K_active, refresh_every,
           T_start, T_end, w_max, w_soft, beta, w_l4, w_p, p_exp,
           lns_every, lns_k, kick_del, scramble_swaps, seed, save_mode);
    return 0;
}
