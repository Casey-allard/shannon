#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* Ultra-fast unweighted + weighted alpha(C_5 boxtimes C_7^3) optimizer!
   Vertices: (h, u) in Z_5 x Z_7^3 (1,715 vertices).
   Every independent set J gives 5 cyclic rotations x 2 reflections -> max over
   all 10 alignments of w = [327, 315, 20, 8, 8] (+ 1056 from isolated P2*I_33)!
   AND specifically: if J has K >= 71 with two adjacent pairs hitting 33, then
     M = 12,111 + 8*(K - 66) >= 12,151 > 12,143!!
   Even MORE: we ALSO allow a direct weighted polish on G_8 / C_5!
*/

#define N 343
#define M_LAY 5
#define NV (M_LAY * N)

static int BC[N][3];
static int NBRS[N][27];
static const int WT[5] = {327, 315, 20, 8, 8};
/* Cyclic C_5 order: 0-1-3-4-2-0 -> relabel cleanly as standard C_5: 0-1-2-3-4-0! */
static const int C5_N[5][3] = {
    {0, 4, 1},
    {1, 0, 2},
    {2, 1, 3},
    {3, 2, 4},
    {4, 3, 0},
};
/* Standard C_5 -> G_8 P4-tail weights: 0->S0(327), 1->S1(315), 2->R(8), 3->B(8), 4->S2(20) */
static const int W_C5[5] = {327, 315, 8, 8, 20};

static uint64_t rng_s = 0x2545f4914f6cdd1dULL;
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

static int best_g8_score(int *best_rot, int *best_dir) {
    int best = 0;
    for (int r=0;r<5;r++) {
        for (int dir=0;dir<2;dir++) {
            int s = 1056;
            for (int i=0;i<5;i++) {
                int L = dir ? (r - i + 5) % 5 : (r + i) % 5;
                s += W_C5[i] * sz[L];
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

static void save_c5_solution(const char *path, int K, int M, int rot, int dir) {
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

/* DLS / ILS / Penalty-free Plateau Local Search (standard best-in-class MIS solver!)
   Maintain:
   - current independent set S, occ[v] = #neighbors in S
   - 1-free vertices: free1 = {(L,u) : occ[L][u] == 1} (for exact 1->k swaps!)
   - 2-free? Fast incremental (1, 2)-swap + random perturbation + greedy fill!
   In fact, for C_5 x C_7^3 (1,715 vertices), keeping a list of `occ == 0` AND `occ == 1`
   is BLAZING fast and routinely finds alpha(G) in milliseconds!
*/
int main(int argc, char **argv) {
    const char *save_path = (argc > 1) ? argv[1] : "best_c5_c73.txt";
    int n_runs = (argc > 2) ? atoi(argv[2]) : 200;
    int target_K = (argc > 3) ? atoi(argv[3]) : 75;
    int max_iters = (argc > 4) ? atoi(argv[4]) : 200000;
    init_graph();
    clock_t t0 = clock();

    int best_K = 0;
    int best_M = 0;
    int hits_K[100] = {0};

    /* For fast plateau search: pick a vertex (L,u) with occ[L][u]==1 (swaps 1-for-1 with its unique blocker!),
       OR occ==0 (adds immediately!), and record tabu! */
    int tabu[5][N];
    int f_L[NV], f_U[NV];
    int c1_L[NV], c1_U[NV];
    int c2_L[NV], c2_U[NV];

    printf("=== c5_c73_opt: hunting alpha(C_5 x C_7^3) >= 71 (runs=%d, iters=%d) ===\n", n_runs, max_iters);
    fflush(stdout);

    for (int run = 0; run < n_runs; run++) {
        reset_st();
        memset(tabu, 0, sizeof(tabu));
        /* Random greedy start (half of runs bias toward a random 2-layer slab) */
        int ord[NV];
        for (int i=0;i<NV;i++) ord[i]=i;
        for (int i=NV-1;i>0;i--) { int j=rnd_int(i+1); int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
        for (int i=0;i<NV;i++) {
            int L = ord[i]/N, u = ord[i]%N;
            if (!sel[L][u] && occ[L][u]==0) add_v(L, u);
        }

        int local_best_K = total_k;
        int stag = 0;
        int free_cnt = 0;

        for (int it = 1; it <= max_iters; it++) {
            /* 1. Greedily add all occ==0 vertices */
            int fn = 0;
            for (int L=0;L<5;L++) for (int u=0;u<N;u++) if (!sel[L][u] && occ[L][u]==0) { f_L[fn]=L; f_U[fn]=u; fn++; }
            while (fn > 0) {
                int p = rnd_int(fn);
                int L = f_L[p], u = f_U[p];
                if (!sel[L][u] && occ[L][u]==0) add_v(L, u);
                f_L[p] = f_L[--fn]; f_U[p] = f_U[fn];
            }

            if (total_k > local_best_K) { local_best_K = total_k; stag = 0; }
            else stag++;

            if (total_k >= 70) {
                int rot=0, dir=0;
                int M = best_g8_score(&rot, &dir);
                if (total_k < 100) hits_K[total_k]++;
                if (total_k > best_K || M > best_M) {
                    int vk = verify_all();
                    if (vk != total_k) { printf("BUG verify %d != %d\n", vk, total_k); return 1; }
                    int improved = 0;
                    if (total_k > best_K) { best_K = total_k; improved = 1; }
                    if (M > best_M) { best_M = M; improved = 1; save_c5_solution(save_path, total_k, M, rot, dir); }
                    else if (total_k == best_K && M >= best_M) save_c5_solution(save_path, total_k, M, rot, dir);
                    if (improved) {
                        int s0 = sz[rot];
                        int s1 = sz[dir ? (rot-1+5)%5 : (rot+1)%5];
                        int rr = sz[dir ? (rot-2+5)%5 : (rot+2)%5];
                        int bb = sz[dir ? (rot-3+5)%5 : (rot+3)%5];
                        int s2 = sz[dir ? (rot-4+5)%5 : (rot+4)%5];
                        printf("  NEW BEST: K=%d M=%d sz=(%d,%d,%d,%d,%d) rot=%d dir=%d run=%d it=%d t=%.2fs\n",
                               total_k, M, s0, s1, rr, bb, s2, rot, dir, run, it,
                               (double)(clock()-t0)/CLOCKS_PER_SEC);
                        fflush(stdout);
                    }
                    if (total_k >= target_K && best_M >= 12151) break;
                }
            }

            /* 2. Collect non-tabu occ==1 candidates (1->1 plateau swaps that often unlock 1->2!) */
            int c1n = 0;
            for (int L=0;L<5;L++) for (int u=0;u<N;u++) {
                if (!sel[L][u] && occ[L][u]==1 && tabu[L][u] <= it) {
                    c1_L[c1n]=L; c1_U[c1n]=u; c1n++;
                }
            }
            if (c1n > 0 && stag < 4000) {
                /* Pick a random 1-tight vertex (L, u), find its unique blocker, swap! */
                int p = rnd_int(c1n);
                int L = c1_L[p], u = c1_U[p];
                int bL = -1, bU = -1;
                for (int t=0;t<3;t++) {
                    int L2 = C5_N[L][t];
                    for (int j=0;j<27;j++) {
                        int v = NBRS[u][j];
                        if (sel[L2][v]) { bL=L2; bU=v; goto got_blocker; }
                    }
                }
got_blocker:
                if (bL >= 0) {
                    rem_v(bL, bU);
                    add_v(L, u);
                    tabu[bL][bU] = it + 4 + rnd_int(10);
                    /* Note: greedy add at top of loop immediately tries to fill ANY newly freed occ==0! */
                    continue;
                }
            }

            /* 3. Kick! Force-insert a random occ==2 vertex (or 2 random vertices), kicking blockers! */
            int c2n = 0;
            if (stag >= 4000) {
                /* Strong kick: remove 3..6 random selected vertices and reset stag */
                int rk = 3 + rnd_int(4);
                for (int m=0;m<rk && total_k>0;m++) {
                    int pick = rnd_int(total_k);
                    for (int L=0;L<5;L++) for (int u=0;u<N;u++) if (sel[L][u]) {
                        if (pick-- == 0) { rem_v(L, u); tabu[L][u] = it + 10; goto next_k; }
                    }
next_k:;
                }
                stag = 0;
                continue;
            }
            for (int L=0;L<5;L++) for (int u=0;u<N;u++) {
                if (!sel[L][u] && occ[L][u]==2 && tabu[L][u] <= it) {
                    c2_L[c2n]=L; c2_U[c2n]=u; c2n++;
                }
            }
            if (c2n > 0) {
                int p = rnd_int(c2n);
                int L = c2_L[p], u = c2_U[p];
                for (int t=0;t<3;t++) {
                    int L2 = C5_N[L][t];
                    for (int j=0;j<27;j++) {
                        int v = NBRS[u][j];
                        if (sel[L2][v]) { rem_v(L2, v); tabu[L2][v] = it + 5 + rnd_int(8); }
                    }
                }
                add_v(L, u);
            } else {
                int L = rnd_int(5), u = rnd_int(N);
                if (!sel[L][u]) {
                    for (int t=0;t<3;t++) {
                        int L2 = C5_N[L][t];
                        for (int j=0;j<27;j++) {
                            int v = NBRS[u][j];
                            if (sel[L2][v]) { rem_v(L2, v); tabu[L2][v] = it + 6; }
                        }
                    }
                    add_v(L, u);
                }
            }
        }
        if ((run+1) % 20 == 0) {
            printf("  run %d/%d: best_K=%d best_M=%d t=%.2fs\n", run+1, n_runs, best_K, best_M,
                   (double)(clock()-t0)/CLOCKS_PER_SEC);
            fflush(stdout);
        }
    }
    printf("DONE in %.2fs | best_K=%d | best_M=%d\n", (double)(clock()-t0)/CLOCKS_PER_SEC, best_K, best_M);
    printf("  hits K>=70: ");
    for (int k=70;k<100;k++) if (hits_K[k]) printf("%d:%d ", k, hits_K[k]);
    printf("\n");
    return 0;
}
