#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

// Fast targeted-move Flat-Spectrum (non-Bohr) & Subrank-Perturbation SA engine for C_7^{\boxtimes 6}
// N = 117649. Strictly feasible independent set at ALL times (nconf == 0) via exact free_v[] + tight[] in N(u)!
// Active-set top-K (K=128) antipodal Fourier tracking in O(K) per move + exact 6D radix-7 FFT refresh!
//
// Usage:
//   ./search_flat_v2 <mode:flatten|grow|subrank> <seed_path|random> <out_path>
//                    <M_min> <steps> <w_max> <w_L4> <T0> <T1> <seed> [orth_basis(k*6 ints)]

#define N 117649
#define K_ACTIVE 128
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static uint64_t rng_state;
static inline uint64_t xorshift64(void) {
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    rng_state = x;
    return x;
}
static inline double rand_double(void) {
    return (xorshift64() >> 11) * (1.0 / 9007199254740992.0);
}

static const int pow7[6] = {16807, 2401, 343, 49, 7, 1};
static int vcoord[N][6];
static int sh_tbl[7][3];
static int sub7_tbl[13];
static double wr[7], wi[7];
static double tmp_r[N], tmp_i[N], fr[N], fi[N];

static void init_tables(void) {
    for (int u = 0; u < N; u++) {
        int x = u;
        for (int j = 5; j >= 0; j--) { vcoord[u][j] = x % 7; x /= 7; }
    }
    for (int x = 0; x < 7; x++) {
        sh_tbl[x][0] = (x + 6) % 7;
        sh_tbl[x][1] = x;
        sh_tbl[x][2] = (x + 1) % 7;
    }
    for (int d = -6; d <= 6; d++) sub7_tbl[d + 6] = (d + 7) % 7;
    for (int k = 0; k < 7; k++) {
        double ang = -2.0 * M_PI * (double)k / 7.0;
        wr[k] = cos(ang); wi[k] = sin(ang);
    }
}

static void fft6d_7(const uint8_t *ind, double *out_r, double *out_i) {
    for (int u = 0; u < N; u++) { out_r[u] = (double)ind[u]; out_i[u] = 0.0; }
    for (int axis = 0; axis < 6; axis++) {
        int stride = pow7[axis], block = stride * 7;
        for (int base = 0; base < N; base += block) {
            for (int off = 0; off < stride; off++) {
                int idx0 = base + off;
                double ar[7], ai[7];
                for (int k = 0; k < 7; k++) { int p = idx0 + k * stride; ar[k] = out_r[p]; ai[k] = out_i[p]; }
                for (int m = 0; m < 7; m++) {
                    double sr = ar[0], si = ai[0];
                    for (int k = 1; k < 7; k++) {
                        int km = (k * m) % 7;
                        sr += ar[k] * wr[km] - ai[k] * wi[km];
                        si += ar[k] * wi[km] + ai[k] * wr[km];
                    }
                    int p = idx0 + m * stride;
                    tmp_r[p] = sr; tmp_i[p] = si;
                }
            }
        }
        memcpy(out_r, tmp_r, sizeof(tmp_r));
        memcpy(out_i, tmp_i, sizeof(tmp_i));
    }
}

static inline int is_canon_nz(int chi) {
    if (chi == 0) return 0;
    for (int j = 0; j < 6; j++) {
        int c = vcoord[chi][j];
        if (c != 0) return (c <= 3);
    }
    return 0;
}
static inline int encode_vec(const int c[6]) {
    int id = 0; for (int j = 0; j < 6; j++) id = id * 7 + c[j]; return id;
}
static inline int are_adj(int u, int v) {
    const int *vu = vcoord[u], *vv = vcoord[v];
    for (int c = 0; c < 6; c++) {
        int d = vu[c] - vv[c];
        if (d < 0) d = -d;
        if (d > 3) d = 7 - d;
        if (d > 1) return 0;
    }
    return u != v;
}

static uint8_t inI[N];
static uint16_t cnt[N];
static int Ilist[N], pos[N];
static int free_v[N], fpos[N];
static int M = 0, nfree = 0;

static inline void free_add(int w) { fpos[w] = nfree; free_v[nfree++] = w; }
static inline void free_rem(int w) {
    int p = fpos[w], l = free_v[--nfree];
    free_v[p] = l; fpos[l] = p; fpos[w] = -1;
}

// Active Fourier modes
static int n_orth = 0, orth_vec[3][6];
static uint8_t in_W[N];
static int act_c[K_ACTIVE][6];
static double act_sr[K_ACTIVE], act_si[K_ACTIVE];
static int n_act = 0;
static double global_max_out = 1.0, global_max_all = 1.0;

static void build_W_mask(void) {
    for (int chi = 0; chi < N; chi++) {
        int ok = 1;
        for (int r = 0; r < n_orth; r++) {
            int dot = 0;
            for (int j = 0; j < 6; j++) dot += vcoord[chi][j] * orth_vec[r][j];
            if (dot % 7 != 0) { ok = 0; break; }
        }
        in_W[chi] = (uint8_t)ok;
    }
}

typedef struct { int chi; double m2; } ModeItem;
static int cmp_mode_desc(const void *a, const void *b) {
    double x = ((const ModeItem *)a)->m2, y = ((const ModeItem *)b)->m2;
    return (x < y) - (x > y);
}

static void refresh_modes(int subrank_only) {
    fft6d_7(inI, fr, fi);
    ModeItem top[K_ACTIVE];
    int nt = 0, min_i = 0;
    double min_m2 = -1.0, mx_all = 0.0, mx_out = 0.0;
    for (int chi = 1; chi < N; chi++) {
        double m2 = fr[chi] * fr[chi] + fi[chi] * fi[chi];
        if (m2 > mx_all) mx_all = m2;
        if (subrank_only && in_W[chi]) continue;
        if (m2 > mx_out) mx_out = m2;
        if (!is_canon_nz(chi)) continue;
        if (nt < K_ACTIVE) {
            top[nt].chi = chi; top[nt].m2 = m2;
            if (nt == 0 || m2 < min_m2) { min_m2 = m2; min_i = nt; }
            nt++;
        } else if (m2 > min_m2) {
            top[min_i].chi = chi; top[min_i].m2 = m2;
            min_m2 = top[0].m2; min_i = 0;
            for (int k = 1; k < K_ACTIVE; k++) if (top[k].m2 < min_m2) { min_m2 = top[k].m2; min_i = k; }
        }
    }
    qsort(top, nt, sizeof(ModeItem), cmp_mode_desc);
    n_act = nt;
    for (int k = 0; k < nt; k++) {
        int ch = top[k].chi;
        for (int j = 0; j < 6; j++) act_c[k][j] = vcoord[ch][j];
        act_sr[k] = fr[ch]; act_si[k] = fi[ch];
    }
    double invM = (M > 0) ? 1.0 / (double)M : 1.0;
    global_max_all = sqrt(mx_all) * invM;
    global_max_out = sqrt(mx_out) * invM;
}

static void add_v(int u, int upd_act) {
    free_rem(u);
    inI[u] = 1; pos[u] = M; Ilist[M++] = u;
    int x0 = vcoord[u][0], x1 = vcoord[u][1], x2 = vcoord[u][2];
    int x3 = vcoord[u][3], x4 = vcoord[u][4], x5 = vcoord[u][5];
    for (int d0 = 0; d0 < 3; d0++) {
        int b0 = sh_tbl[x0][d0] * 16807;
        for (int d1 = 0; d1 < 3; d1++) {
            int b1 = b0 + sh_tbl[x1][d1] * 2401;
            for (int d2 = 0; d2 < 3; d2++) {
                int b2 = b1 + sh_tbl[x2][d2] * 343;
                for (int d3 = 0; d3 < 3; d3++) {
                    int b3 = b2 + sh_tbl[x3][d3] * 49;
                    for (int d4 = 0; d4 < 3; d4++) {
                        int b4 = b3 + sh_tbl[x4][d4] * 7;
                        for (int d5 = 0; d5 < 3; d5++) {
                            int w = b4 + sh_tbl[x5][d5];
                            if (w != u && cnt[w]++ == 0 && !inI[w]) free_rem(w);
                        }
                    }
                }
            }
        }
    }
    if (upd_act) {
        const int *vu = vcoord[u];
        for (int k = 0; k < n_act; k++) {
            const int *ck = act_c[k];
            int dot = (vu[0]*ck[0] + vu[1]*ck[1] + vu[2]*ck[2] + vu[3]*ck[3] + vu[4]*ck[4] + vu[5]*ck[5]) % 7;
            act_sr[k] += wr[dot]; act_si[k] += wi[dot];
        }
    }
}

static void rem_v(int u, int upd_act) {
    inI[u] = 0;
    int p = pos[u], l = Ilist[--M];
    Ilist[p] = l; pos[l] = p; pos[u] = -1;
    int x0 = vcoord[u][0], x1 = vcoord[u][1], x2 = vcoord[u][2];
    int x3 = vcoord[u][3], x4 = vcoord[u][4], x5 = vcoord[u][5];
    for (int d0 = 0; d0 < 3; d0++) {
        int b0 = sh_tbl[x0][d0] * 16807;
        for (int d1 = 0; d1 < 3; d1++) {
            int b1 = b0 + sh_tbl[x1][d1] * 2401;
            for (int d2 = 0; d2 < 3; d2++) {
                int b2 = b1 + sh_tbl[x2][d2] * 343;
                for (int d3 = 0; d3 < 3; d3++) {
                    int b3 = b2 + sh_tbl[x3][d3] * 49;
                    for (int d4 = 0; d4 < 3; d4++) {
                        int b4 = b3 + sh_tbl[x4][d4] * 7;
                        for (int d5 = 0; d5 < 3; d5++) {
                            int w = b4 + sh_tbl[x5][d5];
                            if (w != u && --cnt[w] == 0 && !inI[w]) free_add(w);
                        }
                    }
                }
            }
        }
    }
    if (cnt[u] == 0) free_add(u);
    if (upd_act) {
        const int *vu = vcoord[u];
        for (int k = 0; k < n_act; k++) {
            const int *ck = act_c[k];
            int dot = (vu[0]*ck[0] + vu[1]*ck[1] + vu[2]*ck[2] + vu[3]*ck[3] + vu[4]*ck[4] + vu[5]*ck[5]) % 7;
            act_sr[k] -= wr[dot]; act_si[k] -= wi[dot];
        }
    }
}

static int gather_tight(int u, int *out) {
    int nt = 0;
    int x0 = vcoord[u][0], x1 = vcoord[u][1], x2 = vcoord[u][2];
    int x3 = vcoord[u][3], x4 = vcoord[u][4], x5 = vcoord[u][5];
    for (int d0 = 0; d0 < 3; d0++) {
        int b0 = sh_tbl[x0][d0] * 16807;
        for (int d1 = 0; d1 < 3; d1++) {
            int b1 = b0 + sh_tbl[x1][d1] * 2401;
            for (int d2 = 0; d2 < 3; d2++) {
                int b2 = b1 + sh_tbl[x2][d2] * 343;
                for (int d3 = 0; d3 < 3; d3++) {
                    int b3 = b2 + sh_tbl[x3][d3] * 49;
                    for (int d4 = 0; d4 < 3; d4++) {
                        int b4 = b3 + sh_tbl[x4][d4] * 7;
                        for (int d5 = 0; d5 < 3; d5++) {
                            int w = b4 + sh_tbl[x5][d5];
                            if (w != u && !inI[w] && cnt[w] == 1) out[nt++] = w;
                        }
                    }
                }
            }
        }
    }
    return nt;
}

static void eval_swap_modes(int u, int v, int curM, double *out_max_sq, double *out_l4) {
    const int *vu = vcoord[u], *vv = vcoord[v];
    double mx = 0.0, s4 = 0.0;
    for (int k = 0; k < n_act; k++) {
        const int *ck = act_c[k];
        int du = (vu[0]*ck[0] + vu[1]*ck[1] + vu[2]*ck[2] + vu[3]*ck[3] + vu[4]*ck[4] + vu[5]*ck[5]) % 7;
        int dv = (vv[0]*ck[0] + vv[1]*ck[1] + vv[2]*ck[2] + vv[3]*ck[3] + vv[4]*ck[4] + vv[5]*ck[5]) % 7;
        double nr = act_sr[k] - wr[du] + wr[dv];
        double ni = act_si[k] - wi[du] + wi[dv];
        double m2 = nr * nr + ni * ni;
        if (m2 > mx) mx = m2;
        s4 += m2 * m2;
    }
    double invM2 = 1.0 / ((double)curM * (double)curM);
    *out_max_sq = mx * invM2;
    *out_l4 = 2.0 * s4 * invM2 * invM2;
}

static void eval_cur_modes(int curM, double *out_max_sq, double *out_l4) {
    double mx = 0.0, s4 = 0.0;
    for (int k = 0; k < n_act; k++) {
        double m2 = act_sr[k] * act_sr[k] + act_si[k] * act_si[k];
        if (m2 > mx) mx = m2;
        s4 += m2 * m2;
    }
    double invM2 = 1.0 / ((double)curM * (double)curM);
    *out_max_sq = mx * invM2;
    *out_l4 = 2.0 * s4 * invM2 * invM2;
}

static int verify_exact(const int *pts, int m) {
    static uint8_t chk[N];
    memset(chk, 0, N);
    for (int i = 0; i < m; i++) {
        if (pts[i] < 0 || pts[i] >= N || chk[pts[i]]) return 0;
        chk[pts[i]] = 1;
    }
    for (int i = 0; i < m; i++) {
        for (int j = i + 1; j < m; j++) {
            if (are_adj(pts[i], pts[j])) return 0;
        }
    }
    return 1;
}

static double exact_l4_from_fft(const uint8_t *ind, int m) {
    fft6d_7(ind, fr, fi);
    double invM4 = 1.0 / ((double)m * m * m * m);
    double s = 0.0;
    for (int chi = 1; chi < N; chi++) {
        double m2 = fr[chi] * fr[chi] + fi[chi] * fi[chi];
        s += m2 * m2;
    }
    return s * invM4;
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s mode(flatten|grow|subrank) seed|random out M_min steps w_max w_L4 T0 T1 rng_seed [orth...]\n", argv[0]);
        return 1;
    }
    init_tables();
    const char *mode = argv[1];
    const char *seed_path = argv[2];
    const char *out_path = argv[3];
    int M_min = atoi(argv[4]);
    long steps = atol(argv[5]);
    double w_max = atof(argv[6]);
    double w_L4 = atof(argv[7]);
    double T0 = atof(argv[8]);
    double T1 = atof(argv[9]);
    rng_state = (uint64_t)strtoull(argv[10], NULL, 10);
    if (!rng_state) rng_state = 123456789ULL;

    int is_sub = (strcmp(mode, "subrank") == 0);
    int is_grow = (strcmp(mode, "grow") == 0);
    int argi = 11;
    n_orth = 0;
    while (is_sub && argi + 6 <= argc && n_orth < 3) {
        for (int j = 0; j < 6; j++) orth_vec[n_orth][j] = (atoi(argv[argi++]) % 7 + 7) % 7;
        n_orth++;
    }
    if (is_sub) build_W_mask();

    memset(inI, 0, N); memset(cnt, 0, sizeof(cnt));
    M = 0; nfree = N;
    for (int i = 0; i < N; i++) { free_v[i] = i; fpos[i] = i; pos[i] = -1; }

    if (strcmp(seed_path, "random") == 0) {
        while (nfree > 0) add_v(free_v[xorshift64() % (uint64_t)nfree], 0);
    } else {
        FILE *fp = fopen(seed_path, "r");
        if (!fp) { perror("fopen seed"); return 2; }
        int v[6];
        while (fscanf(fp, "%d %d %d %d %d %d", &v[0], &v[1], &v[2], &v[3], &v[4], &v[5]) == 6) {
            int id = encode_vec(v);
            if (!inI[id] && cnt[id] == 0) add_v(id, 0);
        }
        fclose(fp);
    }

    refresh_modes(is_sub);
    double cur_msq, cur_l4;
    eval_cur_modes(M, &cur_msq, &cur_l4);
    fprintf(stderr, "INIT mode=%s M=%d nfree=%d max_all=%.4f max_out=%.4f\n",
            mode, M, nfree, global_max_all, global_max_out);

    int *bestI = malloc(N * sizeof(int));
    int bestM = M;
    double best_score = (is_grow ? -(double)M : 0.0)
        + (M < M_min ? 100.0 * (double)(M_min - M) : 0.0)
        + w_max * global_max_out * global_max_out;
    memcpy(bestI, Ilist, M * sizeof(int));

    int tight[728];
    double log_r = log(T1 / T0);
    long accepted = 0, since_ref = 0, ref_every = 800;

    for (long st = 0; st < steps; st++) {
        double prog = (double)st / (double)steps;
        double T = T0 * exp(log_r * prog);

        // Always greedily fill free vertices when available (strictly improves M and usually flattens!)
        while (nfree > 0) {
            int v = free_v[xorshift64() % (uint64_t)nfree];
            add_v(v, 1);
            since_ref++;
            eval_cur_modes(M, &cur_msq, &cur_l4);
        }

        double cur_E = (is_grow ? -(double)M : 0.0)
            + (M < M_min ? 10.0 * (double)(M_min - M) : 0.0)
            + w_max * cur_msq + w_L4 * cur_l4;

        int u = Ilist[xorshift64() % (uint64_t)M];
        int nt = gather_tight(u, tight);
        int mv = (int)(xorshift64() % 10);

        if (nt >= 2 && mv < 4) {
            // Try 1-out, 2-in (strictly increases M by +1!)
            int fa = -1, fb = -1;
            for (int tries = 0; tries < 24 && fa < 0; tries++) {
                int a = tight[xorshift64() % (uint64_t)nt];
                int b = tight[xorshift64() % (uint64_t)nt];
                if (a != b && !are_adj(a, b)) { fa = a; fb = b; }
            }
            if (fa >= 0) {
                double old_msq = cur_msq, old_l4 = cur_l4;
                rem_v(u, 1); add_v(fa, 1); add_v(fb, 1);
                eval_cur_modes(M, &cur_msq, &cur_l4);
                double new_E = (is_grow ? -(double)M : 0.0)
                    + (M < M_min ? 10.0 * (double)(M_min - M) : 0.0)
                    + w_max * cur_msq + w_L4 * cur_l4;
                double dE = new_E - cur_E;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    accepted++; since_ref += 2;
                } else {
                    rem_v(fb, 1); rem_v(fa, 1); add_v(u, 1);
                    cur_msq = old_msq; cur_l4 = old_l4;
                }
            }
        } else if (nt >= 1 && mv < 9) {
            // Pick best of up to 6 candidates in tight[] for targeted 1-swap!
            int best_w = -1;
            double best_nmsq = 1e9, best_nl4 = 1e9, best_nE = 1e18;
            int nsamp = (nt < 6) ? nt : 6;
            for (int s = 0; s < nsamp; s++) {
                int w = (nt <= 6) ? tight[s] : tight[xorshift64() % (uint64_t)nt];
                double nmsq, nl4;
                eval_swap_modes(u, w, M, &nmsq, &nl4);
                double nE = (is_grow ? -(double)M : 0.0)
                    + (M < M_min ? 10.0 * (double)(M_min - M) : 0.0)
                    + w_max * nmsq + w_L4 * nl4;
                if (nE < best_nE) { best_nE = nE; best_w = w; best_nmsq = nmsq; best_nl4 = nl4; }
            }
            if (best_w >= 0) {
                double dE = best_nE - cur_E;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    rem_v(u, 1); add_v(best_w, 1);
                    cur_msq = best_nmsq; cur_l4 = best_nl4;
                    accepted++; since_ref++;
                }
            }
        } else if (M > M_min) {
            // Occasional remove if M > M_min to open space for 1-out / 2-in or flattening!
            if (rand_double() < 0.25) {
                double old_msq = cur_msq, old_l4 = cur_l4;
                rem_v(u, 1);
                eval_cur_modes(M, &cur_msq, &cur_l4);
                double new_E = (is_grow ? -(double)M : 0.0)
                    + (M < M_min ? 10.0 * (double)(M_min - M) : 0.0)
                    + w_max * cur_msq + w_L4 * cur_l4;
                double dE = new_E - cur_E;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    accepted++; since_ref++;
                } else {
                    add_v(u, 1);
                    cur_msq = old_msq; cur_l4 = old_l4;
                }
            }
        }

        if (since_ref >= ref_every || st == steps - 1) {
            since_ref = 0;
            refresh_modes(is_sub);
            cur_msq = global_max_out * global_max_out;
            eval_cur_modes(M, &cur_msq, &cur_l4);
            double sc = (is_grow ? -(double)M : 0.0)
                + (M < M_min ? 100.0 * (double)(M_min - M) : 0.0)
                + w_max * global_max_out * global_max_out;
            if (sc < best_score) {
                best_score = sc;
                bestM = M;
                memcpy(bestI, Ilist, M * sizeof(int));
            }
        }
    }

    if (!verify_exact(bestI, bestM)) { fprintf(stderr, "FATAL: conflict!\n"); return 3; }

    // Exact final audit
    memset(inI, 0, N);
    for (int i = 0; i < bestM; i++) inI[bestI[i]] = 1;
    M = bestM;
    refresh_modes(is_sub);
    double exact_l4 = exact_l4_from_fft(inI, bestM);

    printf("RESULT mode=%s M=%d max_all=%.6f max_out=%.6f L4=%.6f accepted=%ld\n",
           mode, bestM, global_max_all, global_max_out, exact_l4, accepted);

    if (strcmp(out_path, "-") != 0) {
        FILE *fp = fopen(out_path, "w");
        if (!fp) { perror("fopen"); return 4; }
        for (int i = 0; i < bestM; i++) {
            const int *v = vcoord[bestI[i]];
            fprintf(fp, "%d %d %d %d %d %d\n", v[0], v[1], v[2], v[3], v[4], v[5]);
        }
        fclose(fp);
    }
    free(bestI);
    return 0;
}
