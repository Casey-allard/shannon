#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* c5_c73_opt2: Barrier-free weighted Tabu/SA solver for C_5 boxtimes C_7^3!
   Uses symmetric homotopy weights w_P = [2P+1, P+1, 1, 1, P+1] on the C_5 cycle
     0: S0 (327) -- 1: S1 (315) -- 2: R (8) -- 3: B (8) -- 4: S2 (20) -- 0
   So score_P = K + P*(|S0|+|S1|) + P*(|S0|+|S2|), with ZERO 315:20 trap!
   Also logs:
     - best unweighted alpha(C_5 x C_7^3) = K
     - best exact M = 1056 + max_{D10}(327|S0|+315|S1|+20|S2|+8|R|+8|B|)
     - saves any witness with M >= 12,143 (and specifically M >= 12,144 -> NEW RECORD!)
*/

#define N 343
#define NV (5 * N)

static int BC[N][3];
static int NBRS[N][27];
static const int C5_N[5][3] = {
    {0, 4, 1},
    {1, 0, 2},
    {2, 1, 3},
    {3, 2, 4},
    {4, 3, 0},
};
static const int W_REAL[5] = {327, 315, 8, 8, 20};

static uint64_t rng_s = 0xdeadbeefcafebabeULL;
static inline uint64_t xrand(void) {
    uint64_t x = rng_s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_s = x;
    return x * 2685821657736338717ULL;
}
static inline int rnd_int(int n) { return (int)(xrand() % (uint64_t)n); }
static inline double r01(void) { return (double)(xrand() >> 11) * (1.0 / 9007199254740992.0); }

static void init_graph(void) {
    for (int i=0;i<N;i++) { BC[i][0]=i/49; BC[i][1]=(i/7)%7; BC[i][2]=i%7; }
    for (int i=0;i<N;i++) {
        int c=0;
        for (int j=0;j<N;j++) {
            int ok=1;
            for (int k=0;k<3;k++) { int d=abs(BC[i][k]-BC[j][k]); if (!(d<=1||d==6)) { ok=0; break; } }
            if (ok) NBRS[i][c++]=j;
        }
    }
}

static uint8_t sel[5][N];
static int16_t occ[5][N];
static int sz[5];
static int total_k;

static inline void reset_st(void) {
    memset(sel, 0, sizeof(sel));
    memset(occ, 0, sizeof(occ));
    memset(sz, 0, sizeof(sz));
    total_k = 0;
}

static inline void add_v(int L, int u) {
    sel[L][u] = 1; sz[L]++; total_k++;
    for (int t=0;t<3;t++) {
        int L2 = C5_N[L][t];
        for (int j=0;j<27;j++) occ[L2][NBRS[u][j]]++;
    }
}

static inline void rem_v(int L, int u) {
    sel[L][u] = 0; sz[L]--; total_k--;
    for (int t=0;t<3;t++) {
        int L2 = C5_N[L][t];
        for (int j=0;j<27;j++) occ[L2][NBRS[u][j]]--;
    }
}

static int best_real_M(int *best_rot, int *best_dir) {
    int best = 0;
    for (int r=0;r<5;r++) {
        for (int dir=0;dir<2;dir++) {
            int s = 1056;
            for (int i=0;i<5;i++) {
                int L = dir ? (r - i + 5) % 5 : (r + i) % 5;
                s += W_REAL[i] * sz[L];
            }
            if (s > best) { best = s; *best_rot = r; *best_dir = dir; }
        }
    }
    return best;
}

static int verify_all(void) {
    int tot = 0;
    for (int L=0;L<5;L++) {
        int c=0;
        for (int u=0;u<N;u++) if (sel[L][u]) {
            c++;
            for (int t=0;t<3;t++) {
                int L2 = C5_N[L][t];
                for (int j=0;j<27;j++) {
                    int v = NBRS[u][j];
                    if (L2==L && v==u) continue;
                    if (sel[L2][v]) return -1;
                }
            }
        }
        if (c != sz[L]) return -2;
        tot += c;
    }
    return tot;
}

static void save_sol(const char *path, int K, int M, int rot, int dir) {
    FILE *f = fopen(path, "w");
    if (!f) return;
    const char *names[5] = {"S0", "S1", "R", "B", "S2"};
    int s0 = sz[rot];
    int s1 = sz[dir ? (rot - 1 + 5)%5 : (rot + 1)%5];
    int rr = sz[dir ? (rot - 2 + 5)%5 : (rot + 2)%5];
    int bb = sz[dir ? (rot - 3 + 5)%5 : (rot + 3)%5];
    int s2 = sz[dir ? (rot - 4 + 5)%5 : (rot + 4)%5];
    fprintf(f, "# K=%d M=%d layers_C5=(%d,%d,%d,%d,%d)\n", K, M, s0, s1, rr, bb, s2);
    for (int i=0;i<5;i++) {
        int L = dir ? (rot - i + 5) % 5 : (rot + i) % 5;
        fprintf(f, "# %s %d\n", names[i], sz[L]);
        for (int u=0;u<N;u++) if (sel[L][u]) fprintf(f, "%d %d %d\n", BC[u][0], BC[u][1], BC[u][2]);
    }
    fclose(f);
}

static void greedy_fill(const int w[5]) {
    int ord[N]; for (int i=0;i<N;i++) ord[i]=i;
    /* Priority order by descending w */
    int lp[5] = {0,1,2,3,4};
    for (int i=0;i<5;i++) for (int j=i+1;j<5;j++) if (w[lp[j]] > w[lp[i]]) { int t=lp[i]; lp[i]=lp[j]; lp[j]=t; }
    for (int pi=0;pi<5;pi++) {
        int L = lp[pi];
        for (int i=N-1;i>0;i--) { int j=rnd_int(i+1); int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
        for (int i=0;i<N;i++) if (!sel[L][ord[i]] && occ[L][ord[i]]==0) add_v(L, ord[i]);
    }
}

/* Compute exact weighted score for given w[5] */
static inline int wscore(const int w[5]) {
    return w[0]*sz[0] + w[1]*sz[1] + w[2]*sz[2] + w[3]*sz[3] + w[4]*sz[4];
}

int main(int argc, char **argv) {
    const char *save_path = (argc > 1) ? argv[1] : "best_c5_c73_v2.txt";
    init_graph();
    clock_t t0 = clock();

    int best_K = 0, best_M = 0;
    int best_K_s01 = 0, best_K_both = 0;
    int best_M_s01_33[40] = {0}; /* best K when |S0|+|S1|==33 and |S0|+|S2|==33 by |S0|! */
    int saved_cnt = 0;

    /* Schedule of symmetric homotopy weights w = [2P+1, P+1, 1, 1, P+1] */
    /* Plus pure unweighted P=0, plus strong P=5,8,15! */
    const int Ps[] = {0, 1, 2, 3, 5, 8, 12, 20, 40};
    const int nP = (int)(sizeof(Ps) / sizeof(Ps[0]));
    const int runs_per_P = 12;
    const int iters = 35000;

    int tabu[5][N];
    int best_delta_L[NV], best_delta_U[NV];

    printf("=== c5_c73_opt2: symmetric homotopy sweep for K>=71 & |S0|+|S1|=|S0|+|S2|=33 ===\n");
    fflush(stdout);

    for (int pi = 0; pi < nP; pi++) {
        int P = Ps[pi];
        int w[5] = {2*P + 1, P + 1, 1, 1, P + 1};
        double T_base = (P == 0) ? 0.5 : (0.6 * P + 0.5);
        int local_best_M = 0, local_best_K = 0;
        int best_pair_sum = 0;
        int best_K_tight = 0;

        for (int run = 0; run < runs_per_P; run++) {
            reset_st();
            memset(tabu, 0, sizeof(tabu));
            /* Random start: half use greedy in random order, half start from a random layer-0..4 bias */
            if (run % 2 == 0) {
                greedy_fill(w);
            } else {
                int ord[NV]; for (int i=0;i<NV;i++) ord[i]=i;
                for (int i=NV-1;i>0;i--) { int j=rnd_int(i+1); int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
                for (int i=0;i<NV;i++) {
                    int L = ord[i]/N, u = ord[i]%N;
                    if (!sel[L][u] && occ[L][u]==0) add_v(L, u);
                }
            }

            /* Optional homotopy for P>=5: first run with small P=2? No, direct SA + Tabu! */
            int stag = 0;
            int best_ws = wscore(w);
            for (int it = 1; it <= iters; it++) {
                /* 1. Greedily add any occ==0 vertices (single fast pass!) */
                for (int L=0;L<5;L++) {
                    int pick_start = rnd_int(N);
                    for (int k=0;k<N;k++) {
                        int u = (pick_start + k) % N;
                        if (!sel[L][u] && occ[L][u]==0) add_v(L, u);
                    }
                }

                /* Track metrics */
                int ws = wscore(w);
                if (ws > best_ws) { best_ws = ws; stag = 0; }
                else stag++;

                if (total_k > local_best_K) local_best_K = total_k;
                if (total_k > best_K) {
                    if (verify_all() == total_k) {
                        best_K = total_k;
                        int r0=0,d0=0, M0=best_real_M(&r0,&d0);
                        printf("  NEW BEST K=%d (M=%d) sz=(%d,%d,%d,%d,%d) P=%d run=%d it=%d t=%.2fs\n",
                               best_K, M0, sz[0], sz[1], sz[2], sz[3], sz[4], P, run, it,
                               (double)(clock()-t0)/CLOCKS_PER_SEC);
                        fflush(stdout);
                    }
                }
                int p01 = sz[0] + sz[1], p04 = sz[0] + sz[4];
                if (p01 + p04 > best_pair_sum) best_pair_sum = p01 + p04;
                if (p01 == 33 && p04 == 33) {
                    if (total_k > best_K_tight) best_K_tight = total_k;
                    if (sz[0] < 40 && total_k > best_M_s01_33[sz[0]]) {
                        best_M_s01_33[sz[0]] = total_k;
                    }
                }

                if (total_k >= 68) {
                    int rot=0, dir=0;
                    int M = best_real_M(&rot, &dir);
                    if (M > local_best_M) local_best_M = M;
                    if (M > best_M) {
                        int vk = verify_all();
                        if (vk != total_k) { printf("BUG verify\n"); return 1; }
                        best_M = M;
                        save_sol(save_path, total_k, M, rot, dir);
                        int s0 = sz[rot];
                        int s1 = sz[dir ? (rot-1+5)%5 : (rot+1)%5];
                        int rr = sz[dir ? (rot-2+5)%5 : (rot+2)%5];
                        int bb = sz[dir ? (rot-3+5)%5 : (rot+3)%5];
                        int s2 = sz[dir ? (rot-4+5)%5 : (rot+4)%5];
                        printf("  *** NEW BEST M=%d *** K=%d sz=(%d,%d,%d,%d,%d) P=%d run=%d it=%d t=%.2fs\n",
                               best_M, total_k, s0, s1, rr, bb, s2, P, run, it,
                               (double)(clock()-t0)/CLOCKS_PER_SEC);
                        fflush(stdout);
                        if (best_M >= 12144) {
                            char buf[512];
                            snprintf(buf, sizeof(buf), "%s.rec_%d.txt", save_path, best_M);
                            save_sol(buf, total_k, best_M, rot, dir);
                            saved_cnt++;
                        }
                    } else if (M >= 12143 && saved_cnt < 20) {
                        if (verify_all() == total_k) {
                            char buf[512];
                            snprintf(buf, sizeof(buf), "%s.hit_%d_%d.txt", save_path, M, saved_cnt);
                            save_sol(buf, total_k, M, rot, dir);
                            saved_cnt++;
                        }
                    }
                }

                /* 2. Choose best non-tabu move (force-add (L,u), kick its blockers) using Metropolis!
                   Sample 200 random non-selected vertices -> super fast, smooth barrier tunneling!
                   Wait: also do exact full scan of occ==1 when P == 0! */
                int best_d = -100000;
                int n_bd = 0;
                double T = T_base * (1.0 - 0.85 * ((double)it / (double)iters));
                if (T < 0.15) T = 0.15;

                int chosen_L = -1, chosen_U = -1;
                if (P == 0) {
                    /* Fast exact occ==1 plateau move */
                    for (int L=0;L<5;L++) for (int u=0;u<N;u++) {
                        if (!sel[L][u] && occ[L][u]==1 && tabu[L][u] <= it) {
                            best_delta_L[n_bd] = L; best_delta_U[n_bd] = u; n_bd++;
                        }
                    }
                    if (n_bd > 0 && stag < 3000) {
                        int p = rnd_int(n_bd);
                        chosen_L = best_delta_L[p]; chosen_U = best_delta_U[p];
                    }
                } else {
                    /* Weighted Metropolis: pick a random candidate with small blocker penalty! */
                    for (int s=0; s<8; s++) {
                        int L = rnd_int(5), u = rnd_int(N);
                        if (sel[L][u] || tabu[L][u] > it) continue;
                        if (occ[L][u] > 3) continue;
                        int d = w[L];
                        for (int t=0;t<3;t++) {
                            int L2 = C5_N[L][t];
                            for (int j=0;j<27;j++) {
                                int v = NBRS[u][j];
                                if (sel[L2][v]) d -= w[L2];
                            }
                        }
                        if (d >= 0 || r01() < exp((double)d / T)) {
                            chosen_L = L; chosen_U = u;
                            break;
                        }
                    }
                }
                if (stag >= 3500) {
                    /* Kick 3..5 random vertices! */
                    int rk = 3 + rnd_int(3);
                    for (int m=0;m<rk && total_k>0;m++) {
                        int pick = rnd_int(total_k);
                        for (int L=0;L<5;L++) for (int u=0;u<N;u++) if (sel[L][u]) {
                            if (pick-- == 0) { rem_v(L, u); tabu[L][u] = it + 8; goto nk; }
                        }
nk:;
                    }
                    stag = 0;
                    continue;
                }
                if (chosen_L < 0) {
                    /* Random low-occ kick */
                    int L = rnd_int(5), u = rnd_int(N);
                    if (!sel[L][u] && occ[L][u] <= 2) { chosen_L = L; chosen_U = u; }
                }
                if (chosen_L >= 0) {
                    for (int t=0;t<3;t++) {
                        int L2 = C5_N[chosen_L][t];
                        for (int j=0;j<27;j++) {
                            int v = NBRS[chosen_U][j];
                            if (sel[L2][v]) { rem_v(L2, v); tabu[L2][v] = it + 4 + rnd_int(8); }
                        }
                    }
                    add_v(chosen_L, chosen_U);
                }
            }
        }
        printf("P=%2d done: local_K=%d local_M=%d best_pair_sum=%d best_K_tight(33,33)=%d | global_K=%d global_M=%d t=%.2fs\n",
               P, local_best_K, local_best_M, best_pair_sum, best_K_tight, best_K, best_M,
               (double)(clock()-t0)/CLOCKS_PER_SEC);
        fflush(stdout);
    }

    printf("\n=== Best tight K (with |S0|+|S1|=|S0|+|S2|=33) by |S0| ===\n");
    for (int s0=0; s0<34; s0++) {
        if (best_M_s01_33[s0] > 0) {
            int M_val = 12111 + 8 * (best_M_s01_33[s0] - 66);
            printf("  |S0|=%2d |S1|=|S2|=%2d: max_K=%d (|I'|=%d, diff=%d, M=%d)\n",
                   s0, 33 - s0, best_M_s01_33[s0], best_M_s01_33[s0] - 66 + s0,
                   best_M_s01_33[s0] - 66, M_val);
        }
    }
    printf("FINAL: best_K=%d best_M=%d total_t=%.2fs\n", best_K, best_M, (double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}
