#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

// Fast C engine for flat-spectrum (non-Bohr) and reduced-rank-Bohr independent sets in C_7^{\boxtimes 6}
// N = 7^6 = 117649.
//
// Features:
//  - Exact independent set maintenance with O(728) coordinate-shift table (no %7 in inner loop)
//  - Exact O(M) incremental additive energy E_add = sum_z r(z)^2 (and L4_nonDC = N*E_add/M^4 - 1)
//  - Exact 6D radix-7 DFT (size 117649) in ~1-2 ms for global Fourier peak refresh
//  - Active-set top-K antipodal mode tracking (O(K) per add/remove)
//  - Modes:
//      flat    : minimize -wM*M + wMax*max_out^2 + wL4*L4_nonDC (with hard or soft M_target)
//      cap     : keep M >= M_target (strong penalty) and minimize max_{chi!=0} |xhat(chi)|
//      subrank : fix subspace W = ker(V^T) (rank 5 or 4) and penalize ALL modes NOT in W!
//                This yields large independent sets whose heavy Fourier modes have F_7-rank <= rank(W).
//      max     : pure unconstrained max independent set polish (with optional soft conflicts)

#define N 117649
#define D 6
#define K_ACTIVE 96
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
static int sh_tbl[7][3]; // (x + d - 1) mod 7 for d in 0,1,2 -> -1,0,+1
static int sub7_tbl[13]; // (a - b + 6) mod 7
static double wr[7], wi[7]; // cos(-2pi*k/7), sin(-2pi*k/7)

static void init_tables(void) {
    for (int u = 0; u < N; u++) {
        int x = u;
        for (int j = 5; j >= 0; j--) {
            vcoord[u][j] = x % 7;
            x /= 7;
        }
    }
    for (int x = 0; x < 7; x++) {
        sh_tbl[x][0] = (x + 6) % 7;
        sh_tbl[x][1] = x;
        sh_tbl[x][2] = (x + 1) % 7;
    }
    for (int d = -6; d <= 6; d++) {
        sub7_tbl[d + 6] = (d + 7) % 7;
    }
    for (int k = 0; k < 7; k++) {
        double ang = -2.0 * M_PI * (double)k / 7.0;
        wr[k] = cos(ang);
        wi[k] = sin(ang);
    }
}

// Fast exact 6D radix-7 DFT of real indicator array ind[N] -> (fr[N], fi[N])
static double tmp_r[N], tmp_i[N];
static void fft6d_7(const uint8_t *ind, double *fr, double *fi) {
    for (int u = 0; u < N; u++) { fr[u] = (double)ind[u]; fi[u] = 0.0; }
    for (int axis = 0; axis < 6; axis++) {
        int stride = pow7[axis];
        int block = stride * 7;
        for (int base = 0; base < N; base += block) {
            for (int off = 0; off < stride; off++) {
                int idx0 = base + off;
                double ar[7], ai[7];
                for (int k = 0; k < 7; k++) {
                    int p = idx0 + k * stride;
                    ar[k] = fr[p];
                    ai[k] = fi[p];
                }
                for (int m = 0; m < 7; m++) {
                    double sr = ar[0], si = ai[0];
                    // unroll k=1..6
                    for (int k = 1; k < 7; k++) {
                        int km = (k * m) % 7;
                        double cr = wr[km], ci = wi[km];
                        sr += ar[k] * cr - ai[k] * ci;
                        si += ar[k] * ci + ai[k] * cr;
                    }
                    int p = idx0 + m * stride;
                    tmp_r[p] = sr;
                    tmp_i[p] = si;
                }
            }
        }
        memcpy(fr, tmp_r, sizeof(tmp_r));
        memcpy(fi, tmp_i, sizeof(tmp_i));
    }
}

static inline int is_canon_nz(int chi) {
    if (chi == 0) return 0;
    // canonical: first nonzero coord in {1, 2, 3}
    for (int j = 0; j < 6; j++) {
        int c = vcoord[chi][j];
        if (c != 0) return (c <= 3);
    }
    return 0;
}

static int encode_vec(const int c[6]) {
    int id = 0;
    for (int j = 0; j < 6; j++) id = id * 7 + c[j];
    return id;
}

static inline int diff_idx(int u, int v) {
    int id = 0;
    for (int j = 0; j < 6; j++) {
        id = id * 7 + sub7_tbl[vcoord[u][j] - vcoord[v][j] + 6];
    }
    return id;
}

static inline int neg_idx(int u) {
    int id = 0;
    for (int j = 0; j < 6; j++) {
        int c = vcoord[u][j];
        id = id * 7 + (c == 0 ? 0 : 7 - c);
    }
    return id;
}

// Neighbor count update (excluding self! Self is tracked by inI[u])
static inline void update_cnt(uint16_t *cnt, int u, int delta) {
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
                        cnt[b4 + sh_tbl[x5][0]] += delta;
                        cnt[b4 + sh_tbl[x5][1]] += delta;
                        cnt[b4 + sh_tbl[x5][2]] += delta;
                    }
                }
            }
        }
    }
    cnt[u] -= delta;
}

static uint8_t inI[N];
static uint16_t cnt[N];
static int Ilist[N];
static int pos[N];
static int M = 0;
static int nconf = 0;
static int diff_cnt[N];
static int64_t E_add = 0; // sum_z diff_cnt[z]^2

// Subspace constraint for subrank mode: chi in W iff dot(chi, basis[r]) == 0 mod 7 for all r < n_orth
static int n_orth = 0;
static int orth_vec[2][6];
static uint8_t allowed_in_W[N]; // 1 if chi is in W

static void build_W_mask(void) {
    for (int chi = 0; chi < N; chi++) {
        int ok = 1;
        for (int r = 0; r < n_orth; r++) {
            int dot = 0;
            for (int j = 0; j < 6; j++) dot += vcoord[chi][j] * orth_vec[r][j];
            if (dot % 7 != 0) { ok = 0; break; }
        }
        allowed_in_W[chi] = (uint8_t)ok;
    }
}

// Active Fourier modes
static int act_chi[K_ACTIVE];
static int act_c[K_ACTIVE][6];
static double act_sr[K_ACTIVE], act_si[K_ACTIVE];
static int n_act = 0;
static double fr[N], fi[N];

typedef struct {
    int chi;
    double mag2;
} ModeItem;

static int cmp_mode_desc(const void *a, const void *b) {
    double x = ((const ModeItem *)a)->mag2;
    double y = ((const ModeItem *)b)->mag2;
    return (x < y) - (x > y);
}

static double global_max_out = 1.0; // max |xhat(chi)| among penalized modes (non-DC, or outside W)
static int global_max_chi = 0;
static double global_sum_out_sq = 0.0;

static void refresh_active_modes(int penalize_W_only) {
    fft6d_7(inI, fr, fi);
    ModeItem top[K_ACTIVE];
    int nt = 0;
    double min_top = -1.0;
    int min_idx = 0;
    double invM2 = (M > 0) ? 1.0 / ((double)M * (double)M) : 1.0;
    double sum_out = 0.0;
    double mx = 0.0;
    int mx_chi = 0;

    for (int chi = 1; chi < N; chi++) {
        if (penalize_W_only && allowed_in_W[chi]) continue;
        double m2 = fr[chi] * fr[chi] + fi[chi] * fi[chi];
        sum_out += m2 * invM2;
        if (m2 > mx) { mx = m2; mx_chi = chi; }
        if (!is_canon_nz(chi)) continue;
        if (nt < K_ACTIVE) {
            top[nt].chi = chi;
            top[nt].mag2 = m2;
            if (nt == 0 || m2 < min_top) { min_top = m2; min_idx = nt; }
            nt++;
        } else if (m2 > min_top) {
            top[min_idx].chi = chi;
            top[min_idx].mag2 = m2;
            min_top = top[0].mag2; min_idx = 0;
            for (int k = 1; k < K_ACTIVE; k++) {
                if (top[k].mag2 < min_top) { min_top = top[k].mag2; min_idx = k; }
            }
        }
    }
    qsort(top, nt, sizeof(ModeItem), cmp_mode_desc);
    n_act = nt;
    for (int k = 0; k < nt; k++) {
        int ch = top[k].chi;
        act_chi[k] = ch;
        for (int j = 0; j < 6; j++) act_c[k][j] = vcoord[ch][j];
        act_sr[k] = fr[ch];
        act_si[k] = fi[ch];
    }
    global_max_out = sqrt(mx * invM2);
    global_max_chi = mx_chi;
    global_sum_out_sq = sum_out;
}

static void add_vertex(int u, int track_diff, int track_act) {
    int c0 = cnt[u];
    nconf += c0;
    if (track_diff) {
        // diff_cnt[0] goes M -> M+1
        E_add += 2LL * diff_cnt[0] + 1;
        diff_cnt[0]++;
        for (int i = 0; i < M; i++) {
            int w = Ilist[i];
            int d1 = diff_idx(u, w);
            int d2 = neg_idx(d1);
            E_add += 2LL * diff_cnt[d1] + 1;
            diff_cnt[d1]++;
            E_add += 2LL * diff_cnt[d2] + 1;
            diff_cnt[d2]++;
        }
    }
    if (track_act) {
        const int *vu = vcoord[u];
        for (int k = 0; k < n_act; k++) {
            const int *ck = act_c[k];
            int dot = (vu[0]*ck[0] + vu[1]*ck[1] + vu[2]*ck[2] +
                       vu[3]*ck[3] + vu[4]*ck[4] + vu[5]*ck[5]) % 7;
            act_sr[k] += wr[dot];
            act_si[k] += wi[dot];
        }
    }
    inI[u] = 1;
    pos[u] = M;
    Ilist[M++] = u;
    update_cnt(cnt, u, 1);
}

static void rem_vertex(int u, int track_diff, int track_act) {
    update_cnt(cnt, u, -1);
    inI[u] = 0;
    int p = pos[u];
    int last = Ilist[--M];
    S_swap: ;
    Ilist[p] = last;
    pos[last] = p;
    (void)&&S_swap;
    nconf -= cnt[u];
    if (track_diff) {
        E_add += 1 - 2LL * diff_cnt[0];
        diff_cnt[0]--;
        for (int i = 0; i < M; i++) {
            int w = Ilist[i];
            int d1 = diff_idx(u, w);
            int d2 = neg_idx(d1);
            E_add += 1 - 2LL * diff_cnt[d1];
            diff_cnt[d1]--;
            E_add += 1 - 2LL * diff_cnt[d2];
            diff_cnt[d2]--;
        }
    }
    if (track_act) {
        const int *vu = vcoord[u];
        for (int k = 0; k < n_act; k++) {
            const int *ck = act_c[k];
            int dot = (vu[0]*ck[0] + vu[1]*ck[1] + vu[2]*ck[2] +
                       vu[3]*ck[3] + vu[4]*ck[4] + vu[5]*ck[5]) % 7;
            act_sr[k] -= wr[dot];
            act_si[k] -= wi[dot];
        }
    }
}

static double act_max_sq_over_M2(void) {
    if (M <= 0) return 1.0;
    double mx = 0.0;
    for (int k = 0; k < n_act; k++) {
        double s2 = act_sr[k] * act_sr[k] + act_si[k] * act_si[k];
        if (s2 > mx) mx = s2;
    }
    return mx / ((double)M * (double)M);
}

static double act_l4_est(void) {
    if (M <= 0) return 0.0;
    double s = 0.0;
    for (int k = 0; k < n_act; k++) {
        double m2 = act_sr[k] * act_sr[k] + act_si[k] * act_si[k];
        s += m2 * m2;
    }
    double m4 = (double)M * (double)M; m4 *= m4;
    return 2.0 * s / m4;
}

static int verify_exact(const int *pts, int m) {
    static uint8_t chk[N];
    memset(chk, 0, N);
    for (int i = 0; i < m; i++) {
        int u = pts[i];
        if (u < 0 || u >= N || chk[u]) return 0;
        chk[u] = 1;
    }
    for (int i = 0; i < m; i++) {
        int u = pts[i];
        const int *vu = vcoord[u];
        for (int j = i + 1; j < m; j++) {
            const int *vv = vcoord[pts[j]];
            int adj = 1;
            for (int c = 0; c < 6; c++) {
                int d = vu[c] - vv[c];
                if (d < 0) d = -d;
                if (d > 3) d = 7 - d;
                if (d > 1) { adj = 0; break; }
            }
            if (adj) return 0;
        }
    }
    return 1;
}

static void rebuild_diff(void) {
    memset(diff_cnt, 0, sizeof(diff_cnt));
    for (int i = 0; i < M; i++) {
        int u = Ilist[i];
        diff_cnt[0]++;
        for (int j = i + 1; j < M; j++) {
            int d1 = diff_idx(u, Ilist[j]);
            int d2 = neg_idx(d1);
            diff_cnt[d1]++;
            diff_cnt[d2]++;
        }
    }
    E_add = 0;
    for (int z = 0; z < N; z++) E_add += (int64_t)diff_cnt[z] * (int64_t)diff_cnt[z];
}

static void save_pts(const char *path, const int *pts, int m) {
    FILE *fp = fopen(path, "w");
    if (!fp) { perror("fopen"); return; }
    for (int i = 0; i < m; i++) {
        const int *v = vcoord[pts[i]];
        fprintf(fp, "%d %d %d %d %d %d\n", v[0], v[1], v[2], v[3], v[4], v[5]);
    }
    fclose(fp);
}

static int load_pts(const char *path, int *pts, int maxm) {
    FILE *fp = fopen(path, "r");
    if (!fp) { perror("fopen seed"); return -1; }
    int m = 0;
    int v[6];
    while (m < maxm && fscanf(fp, "%d %d %d %d %d %d", &v[0], &v[1], &v[2], &v[3], &v[4], &v[5]) == 6) {
        pts[m++] = encode_vec(v);
    }
    fclose(fp);
    return m;
}

static double cur_l4_exact(void) {
    if (M <= 0) return 0.0;
    double m2 = (double)M * (double)M;
    return (double)N * (double)E_add / (m2 * m2) - 1.0;
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr,
            "Usage: %s <mode:cap|flat|subrank> <seed_path|random> <out_path> "
            "<M_target> <iters> <w_max> <w_L4> <T0> <T1> <seed> [orth_v1(6)] [orth_v2(6)]\n",
            argv[0]);
        return 1;
    }
    init_tables();
    const char *mode = argv[1];
    const char *seed_path = argv[2];
    const char *out_path = argv[3];
    int M_target = atoi(argv[4]);
    long iters = atol(argv[5]);
    double w_max = atof(argv[6]);
    double w_L4 = atof(argv[7]);
    double T0 = atof(argv[8]);
    double T1 = atof(argv[9]);
    rng_state = (uint64_t)strtoull(argv[10], NULL, 10);
    if (rng_state == 0) rng_state = 987654321ULL;

    int is_subrank = (strcmp(mode, "subrank") == 0);
    int is_cap = (strcmp(mode, "cap") == 0);
    int argi = 11;
    n_orth = 0;
    while (is_subrank && argi + 6 <= argc && n_orth < 2) {
        for (int j = 0; j < 6; j++) orth_vec[n_orth][j] = (atoi(argv[argi++]) % 7 + 7) % 7;
        n_orth++;
    }
    if (is_subrank) build_W_mask();

    memset(inI, 0, N);
    memset(cnt, 0, sizeof(cnt));
    M = 0;
    nconf = 0;

    int *seed_pts = malloc(N * sizeof(int));
    if (strcmp(seed_path, "random") == 0) {
        int *order = malloc(N * sizeof(int));
        for (int i = 0; i < N; i++) order[i] = i;
        for (int i = N - 1; i > 0; i--) {
            int j = (int)(xorshift64() % (uint64_t)(i + 1));
            int t = order[i]; order[i] = order[j]; order[j] = t;
        }
        for (int i = 0; i < N; i++) {
            int u = order[i];
            if (cnt[u] == 0) add_vertex(u, 0, 0);
        }
        free(order);
    } else {
        int m_loaded = load_pts(seed_path, seed_pts, N);
        if (m_loaded <= 0) return 2;
        for (int i = 0; i < m_loaded; i++) {
            if (!inI[seed_pts[i]]) add_vertex(seed_pts[i], 0, 0);
        }
    }
    free(seed_pts);

    int track_diff = (!is_subrank && w_L4 > 0.0);
    if (track_diff) rebuild_diff();
    refresh_active_modes(is_subrank);

    double init_l4 = track_diff ? cur_l4_exact() : 0.0;
    fprintf(stderr, "INIT mode=%s M=%d nconf=%d max_out=%.4f sum_out_sq=%.4f L4=%.4f\n",
            mode, M, nconf, global_max_out, global_sum_out_sq, init_l4);

    // Best feasible solution tracking
    int *bestI = malloc(N * sizeof(int));
    int bestM = 0;
    double best_max = 1e9;
    double best_L4 = 1e9;
    double best_score = 1e18;

    // Helper: objective (smaller is better)
    double log_ratio = log(T1 / T0);
    long refresh_every = 1500;
    long since_refresh = 0;

    // Compute current objective value given (M_val, max_sq, l4_val, nconf_val, prog)
    double cur_max_sq = act_max_sq_over_M2();
    double cur_l4 = track_diff ? cur_l4_exact() : act_l4_est();

    // Update best if nconf == 0
    if (nconf == 0 && M > 0) {
        double sc;
        if (is_cap || is_subrank) {
            sc = (M >= M_target ? 0.0 : 50.0 * (double)(M_target - M)) + global_max_out;
        } else {
            sc = -(double)M + w_max * global_max_out * global_max_out + w_L4 * (track_diff ? init_l4 : 0.0);
        }
        bestM = M; best_max = global_max_out; best_L4 = init_l4; best_score = sc;
        memcpy(bestI, Ilist, M * sizeof(int));
    }

    // Main SA loop: supports 1-add, 1-remove, AND 1-swap (remove u in I, add free/low-conf v)
    long accepted = 0;
    for (long it = 0; it < iters; it++) {
        double prog = (double)it / (double)iters;
        double T = T0 * exp(log_ratio * prog);
        double pen_conf = 2.5 + 8.0 * prog;

        // Current energy
        double cur_E;
        if (is_cap || is_subrank) {
            double deficit = (M < M_target) ? (double)(M_target - M) : 0.0;
            cur_E = pen_conf * nconf + 2.0 * deficit + w_max * cur_max_sq + w_L4 * cur_l4;
        } else {
            cur_E = pen_conf * nconf - (double)M + w_max * cur_max_sq + w_L4 * cur_l4;
        }

        int move_type = (int)(xorshift64() % 10);
        if (move_type < 4 && M > 0) {
            // Try a 1-swap: remove u in I, add v not in I (strictly feasible or low-conflict)
            int u = Ilist[xorshift64() % (uint64_t)M];
            int v = (int)(xorshift64() % (uint64_t)N);
            if (inI[v]) continue;
            // Remove u temporarily
            int c_u = cnt[u];
            // Check conflict of v after removing u
            update_cnt(cnt, u, -1);
            int c_v = cnt[v];
            if (nconf == 0 && c_v > 0 && rand_double() < 0.7) {
                // Retry one more random candidate to stay feasible
                int v2 = (int)(xorshift64() % (uint64_t)N);
                if (!inI[v2] && cnt[v2] < c_v) { v = v2; c_v = cnt[v2]; }
            }
            update_cnt(cnt, u, 1);

            // Fast delta for active modes (M unchanged!)
            double new_max_sq = 0.0, new_l4 = 0.0;
            double invM2 = 1.0 / ((double)M * (double)M);
            const int *vu = vcoord[u], *vv = vcoord[v];
            if (track_diff) {
                // do real rem+add if conf is acceptable
                int new_nconf = nconf - c_u + c_v;
                double d_conf = pen_conf * (double)(new_nconf - nconf);
                if (d_conf > 10.0 * T + 5.0) continue; // quick reject
                rem_vertex(u, 1, 1);
                add_vertex(v, 1, 1);
                new_max_sq = act_max_sq_over_M2();
                new_l4 = cur_l4_exact();
                double new_E = (is_cap || is_subrank)
                    ? (pen_conf * nconf + 2.0 * (M < M_target ? M_target - M : 0) + w_max * new_max_sq + w_L4 * new_l4)
                    : (pen_conf * nconf - (double)M + w_max * new_max_sq + w_L4 * new_l4);
                double dE = new_E - cur_E;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    cur_max_sq = new_max_sq;
                    cur_l4 = new_l4;
                    accepted++;
                    since_refresh++;
                } else {
                    // Revert
                    rem_vertex(v, 1, 1);
                    add_vertex(u, 1, 1);
                }
            } else {
                // Zero-copy delta computation for active modes!
                double s_l4 = 0.0;
                for (int k = 0; k < n_act; k++) {
                    const int *ck = act_c[k];
                    int du = (vu[0]*ck[0] + vu[1]*ck[1] + vu[2]*ck[2] +
                              vu[3]*ck[3] + vu[4]*ck[4] + vu[5]*ck[5]) % 7;
                    int dv = (vv[0]*ck[0] + vv[1]*ck[1] + vv[2]*ck[2] +
                              vv[3]*ck[3] + vv[4]*ck[4] + vv[5]*ck[5]) % 7;
                    double nr = act_sr[k] - wr[du] + wr[dv];
                    double ni = act_si[k] - wi[du] + wi[dv];
                    double m2 = nr * nr + ni * ni;
                    if (m2 > new_max_sq) new_max_sq = m2;
                    s_l4 += m2 * m2;
                }
                new_max_sq *= invM2;
                new_l4 = 2.0 * s_l4 * invM2 * invM2;
                int new_nconf = nconf - c_u + c_v;
                double new_E = (is_cap || is_subrank)
                    ? (pen_conf * new_nconf + 2.0 * (M < M_target ? M_target - M : 0) + w_max * new_max_sq + w_L4 * new_l4)
                    : (pen_conf * new_nconf - (double)M + w_max * new_max_sq + w_L4 * new_l4);
                double dE = new_E - cur_E;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    rem_vertex(u, 0, 1);
                    add_vertex(v, 0, 1);
                    cur_max_sq = new_max_sq;
                    cur_l4 = new_l4;
                    accepted++;
                    since_refresh++;
                }
            }
        } else if (move_type < 7) {
            // Try add v (best-of-3 random for low cnt)
            int v = (int)(xorshift64() % (uint64_t)N);
            if (inI[v]) continue;
            int cv = cnt[v];
            for (int tr = 0; tr < 2 && cv > 0; tr++) {
                int v2 = (int)(xorshift64() % (uint64_t)N);
                if (!inI[v2] && cnt[v2] < cv) { v = v2; cv = cnt[v2]; }
            }
            if (cv > 1 && rand_double() < 0.8) continue;
            int newM = M + 1;
            double invM2 = 1.0 / ((double)newM * (double)newM);
            int new_nconf = nconf + cv;
            if (track_diff) {
                double d_conf = pen_conf * (double)cv;
                if (d_conf > 10.0 * T + 5.0) continue;
                add_vertex(v, 1, 1);
                double new_max_sq = act_max_sq_over_M2();
                double new_l4 = cur_l4_exact();
                double new_E = (is_cap || is_subrank)
                    ? (pen_conf * nconf + 2.0 * (M < M_target ? M_target - M : 0) + w_max * new_max_sq + w_L4 * new_l4)
                    : (pen_conf * nconf - (double)M + w_max * new_max_sq + w_L4 * new_l4);
                double dE = new_E - cur_E;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    cur_max_sq = new_max_sq; cur_l4 = new_l4; accepted++; since_refresh++;
                } else {
                    rem_vertex(v, 1, 1);
                }
            } else {
                const int *vv = vcoord[v];
                double new_max_sq = 0.0, s_l4 = 0.0;
                for (int k = 0; k < n_act; k++) {
                    const int *ck = act_c[k];
                    int dv = (vv[0]*ck[0] + vv[1]*ck[1] + vv[2]*ck[2] +
                              vv[3]*ck[3] + vv[4]*ck[4] + vv[5]*ck[5]) % 7;
                    double nr = act_sr[k] + wr[dv];
                    double ni = act_si[k] + wi[dv];
                    double m2 = nr * nr + ni * ni;
                    if (m2 > new_max_sq) new_max_sq = m2;
                    s_l4 += m2 * m2;
                }
                new_max_sq *= invM2;
                double new_l4 = 2.0 * s_l4 * invM2 * invM2;
                double new_E = (is_cap || is_subrank)
                    ? (pen_conf * new_nconf + 2.0 * (newM < M_target ? M_target - newM : 0) + w_max * new_max_sq + w_L4 * new_l4)
                    : (pen_conf * new_nconf - (double)newM + w_max * new_max_sq + w_L4 * new_l4);
                double dE = new_E - cur_E;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    add_vertex(v, 0, 1);
                    cur_max_sq = new_max_sq; cur_l4 = new_l4; accepted++; since_refresh++;
                }
            }
        } else if (M > 1) {
            // Try remove u in I (bias toward conflicted vertices)
            int u = Ilist[xorshift64() % (uint64_t)M];
            if (nconf > 0 && cnt[u] == 0) {
                int u2 = Ilist[xorshift64() % (uint64_t)M];
                if (cnt[u2] > 0) u = u2;
            }
            int cu = cnt[u];
            int newM = M - 1;
            double invM2 = 1.0 / ((double)newM * (double)newM);
            int new_nconf = nconf - cu;
            if (track_diff) {
                rem_vertex(u, 1, 1);
                double new_max_sq = act_max_sq_over_M2();
                double new_l4 = cur_l4_exact();
                double new_E = (is_cap || is_subrank)
                    ? (pen_conf * nconf + 2.0 * (M < M_target ? M_target - M : 0) + w_max * new_max_sq + w_L4 * new_l4)
                    : (pen_conf * nconf - (double)M + w_max * new_max_sq + w_L4 * new_l4);
                double dE = new_E - cur_E;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    cur_max_sq = new_max_sq; cur_l4 = new_l4; accepted++; since_refresh++;
                } else {
                    add_vertex(u, 1, 1);
                }
            } else {
                const int *vu = vcoord[u];
                double new_max_sq = 0.0, s_l4 = 0.0;
                for (int k = 0; k < n_act; k++) {
                    const int *ck = act_c[k];
                    int du = (vu[0]*ck[0] + vu[1]*ck[1] + vu[2]*ck[2] +
                              vu[3]*ck[3] + vu[4]*ck[4] + vu[5]*ck[5]) % 7;
                    double nr = act_sr[k] - wr[du];
                    double ni = act_si[k] - wi[du];
                    double m2 = nr * nr + ni * ni;
                    if (m2 > new_max_sq) new_max_sq = m2;
                    s_l4 += m2 * m2;
                }
                new_max_sq *= invM2;
                double new_l4 = 2.0 * s_l4 * invM2 * invM2;
                double new_E = (is_cap || is_subrank)
                    ? (pen_conf * new_nconf + 2.0 * (newM < M_target ? M_target - newM : 0) + w_max * new_max_sq + w_L4 * new_l4)
                    : (pen_conf * new_nconf - (double)newM + w_max * new_max_sq + w_L4 * new_l4);
                double dE = new_E - cur_E;
                if (dE <= 0.0 || rand_double() < exp(-dE / T)) {
                    rem_vertex(u, 0, 1);
                    cur_max_sq = new_max_sq; cur_l4 = new_l4; accepted++; since_refresh++;
                }
            }
        }

        if (since_refresh >= refresh_every || it == iters - 1) {
            since_refresh = 0;
            refresh_active_modes(is_subrank);
            cur_max_sq = global_max_out * global_max_out;
            if (track_diff) cur_l4 = cur_l4_exact();
            else cur_l4 = act_l4_est();

            if (nconf == 0 && M > 0) {
                double sc;
                if (is_cap || is_subrank) {
                    sc = (M >= M_target ? 0.0 : 50.0 * (double)(M_target - M)) + global_max_out;
                } else {
                    sc = -(double)M + w_max * cur_max_sq + w_L4 * cur_l4;
                }
                if (sc < best_score) {
                    best_score = sc;
                    bestM = M;
                    best_max = global_max_out;
                    best_L4 = track_diff ? cur_l4 : -1.0;
                    memcpy(bestI, Ilist, M * sizeof(int));
                }
            }
        }
    }

    // Final repair to feasibility if needed
    while (nconf > 0 && M > 0) {
        int worst_u = -1, worst_c = -1;
        for (int i = 0; i < M; i++) {
            int u = Ilist[i];
            if (cnt[u] > worst_c) { worst_c = cnt[u]; worst_u = u; }
        }
        rem_vertex(worst_u, track_diff, 0);
    }
    // Check final exact spectrum
    refresh_active_modes(is_subrank);
    double fin_l4 = 0.0;
    if (M > 0) {
        if (!track_diff) rebuild_diff();
        fin_l4 = cur_l4_exact();
    }
    double fin_sc;
    if (is_cap || is_subrank) {
        fin_sc = (M >= M_target ? 0.0 : 50.0 * (double)(M_target - M)) + global_max_out;
    } else {
        fin_sc = -(double)M + w_max * global_max_out * global_max_out + w_L4 * fin_l4;
    }
    if (nconf == 0 && fin_sc < best_score) {
        best_score = fin_sc;
        bestM = M;
        best_max = global_max_out;
        best_L4 = fin_l4;
        memcpy(bestI, Ilist, M * sizeof(int));
    }

    // Exact verification of bestI
    if (!verify_exact(bestI, bestM)) {
        fprintf(stderr, "FATAL: conflict in bestI!\n");
        return 3;
    }
    // Recompute exact global max and L4 of bestI
    memset(inI, 0, N);
    memset(cnt, 0, sizeof(cnt));
    M = 0; nconf = 0;
    for (int i = 0; i < bestM; i++) add_vertex(bestI[i], 0, 0);
    rebuild_diff();
    double exact_l4 = cur_l4_exact();
    refresh_active_modes(0);
    double exact_max_all = global_max_out;
    double exact_max_out = exact_max_all;
    if (is_subrank) {
        refresh_active_modes(1);
        exact_max_out = global_max_out;
    }

    printf("RESULT mode=%s M=%d max_all=%.6f max_out=%.6f L4=%.6f accepted=%ld\n",
           mode, bestM, exact_max_all, exact_max_out, exact_l4, accepted);

    if (strcmp(out_path, "-") != 0) save_pts(out_path, bestI, bestM);
    free(bestI);
    return 0;
}
