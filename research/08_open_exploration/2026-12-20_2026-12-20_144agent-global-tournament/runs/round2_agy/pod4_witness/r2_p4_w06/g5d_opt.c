#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* g5d_opt: Direct 5D C_7^5 optimization of the 6-piece C_5 + K_1 graph (Q0..Q5)
   coupled to the d8_12143 C_5 catalyst (S0=28, S1=5, S2=5, R=22, B=10, I33=33)!
   Exact d=8 size:
     M = 28|Q0| + 5|Q1| + 5|Q3| + 22|Q4| + 10|Q5| + 33|Q2|
   Exact constraints in C_7^5 (16,807 vertices):
     Q0, Q1, Q2, Q3, Q4, Q5 each independent in C_7^5
     Q0 - Q1, Q0 - Q3
     Q1 - Q4
     Q3 - Q5
     Q4 - Q5
     Q2 - ALL (Q0, Q1, Q3, Q4, Q5)
   Note: Starting from d8_12143's Q0..Q5 gives M = 12,143 exact!
   ANY valid move increasing M gives a brand-new verified M >= 12,144 witness in C_7^8!!
*/

#define N5 16807
#define DEG 243

static int POW5[5] = {2401, 343, 49, 7, 1};
static int COORD[N5][5];
static int OFF[DEG]; /* wait: offsets wrap mod 7 per coord! Precompute only shifts? */
static int8_t SH[DEG][5];

/* Layers: 0:Q0(28), 1:Q1(5), 2:Q3(5), 3:Q4(22), 4:Q5(10), 5:Q2(33) */
static const int WT[6] = {28, 5, 5, 22, 10, 33};
/* Adjacency matrix (including self!) */
static const int ADJ[6][6] = {
    {1,0,0,1,1,1},
    {0,1,1,1,0,1},
    {0,1,1,0,1,1},
    {1,1,0,1,0,1},
    {1,0,1,0,1,1},
    {1,1,1,1,1,1},
};
static int NBR_L[6][6];
static int NNBR_L[6];

static uint64_t rng_s = 0x13579bdf2468ace1ULL;
static inline uint64_t xrand(void) {
    uint64_t x = rng_s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_s = x;
    return x * 2685821657736338717ULL;
}
static inline int rnd_int(int n) { return (int)(xrand() % (uint64_t)n); }
static inline double r01(void) { return (double)(xrand() >> 11) * (1.0 / 9007199254740992.0); }

static void init_5d(void) {
    for (int u=0;u<N5;u++) {
        int t=u;
        for (int c=4;c>=0;c--) { COORD[u][c]=t%7; t/=7; }
    }
    int idx=0;
    for (int a=-1;a<=1;a++) for (int b=-1;b<=1;b++) for (int c=-1;c<=1;c++)
        for (int d=-1;d<=1;d++) for (int e=-1;e<=1;e++) {
            SH[idx][0]=a; SH[idx][1]=b; SH[idx][2]=c; SH[idx][3]=d; SH[idx][4]=e; idx++;
        }
    for (int L=0;L<6;L++) {
        int n=0;
        for (int L2=0;L2<6;L2++) if (ADJ[L][L2]) NBR_L[L][n++]=L2;
        NNBR_L[L]=n;
    }
}

static inline int shift_u(int u, int s) {
    int r = 0;
    for (int c=0;c<5;c++) {
        int v = COORD[u][c] + SH[s][c];
        if (v < 0) v += 7;
        else if (v >= 7) v -= 7;
        r += v * POW5[c];
    }
    return r;
}

static uint8_t sel[6][N5];
static int16_t occ[6][N5];
static int sz[6];
static int cur_M;

/* Maintain dense lists of selected vertices per layer for fast sampling! */
static int sel_list[6][500];
static int sel_pos[6][N5];

static inline void add_v(int L, int u) {
    sel[L][u] = 1;
    sel_pos[L][u] = sz[L];
    sel_list[L][sz[L]++] = u;
    cur_M += WT[L];
    int nl = NNBR_L[L];
    for (int s=0;s<DEG;s++) {
        int v = shift_u(u, s);
        for (int t=0;t<nl;t++) occ[NBR_L[L][t]][v]++;
    }
}

static inline void rem_v(int L, int u) {
    sel[L][u] = 0;
    int p = sel_pos[L][u];
    int last = sel_list[L][--sz[L]];
    sel_list[L][p] = last;
    sel_pos[L][last] = p;
    cur_M -= WT[L];
    int nl = NNBR_L[L];
    for (int s=0;s<DEG;s++) {
        int v = shift_u(u, s);
        for (int t=0;t<nl;t++) occ[NBR_L[L][t]][v]--;
    }
}

static int verify_5d(void) {
    int M = 0;
    for (int L=0;L<6;L++) {
        int c=0;
        for (int u=0;u<N5;u++) if (sel[L][u]) {
            c++; M += WT[L];
            for (int s=0;s<DEG;s++) {
                int v = shift_u(u, s);
                for (int t=0;t<NNBR_L[L];t++) {
                    int L2 = NBR_L[L][t];
                    if (L2==L && v==u) continue;
                    if (sel[L2][v]) return -1;
                }
            }
        }
        if (c != sz[L]) return -2;
    }
    return M;
}

static void save_g6(const char *path, int M) {
    FILE *f = fopen(path, "w"); if (!f) return;
    const char *nm[6] = {"Q0","Q1","Q3","Q4","Q5","Q2"};
    fprintf(f, "# M=%d sizes=(%d,%d,%d,%d,%d,%d)\n", M, sz[0],sz[1],sz[2],sz[3],sz[4],sz[5]);
    for (int L=0;L<6;L++) {
        fprintf(f, "# %s %d\n", nm[L], sz[L]);
        for (int i=0;i<sz[L];i++) {
            int u = sel_list[L][i];
            fprintf(f, "%d %d %d %d %d\n", COORD[u][0],COORD[u][1],COORD[u][2],COORD[u][3],COORD[u][4]);
        }
    }
    fclose(f);
}

static void load_g6(const char *path) {
    memset(sel, 0, sizeof(sel));
    memset(occ, 0, sizeof(occ));
    memset(sz, 0, sizeof(sz));
    cur_M = 0;
    FILE *f = fopen(path, "r"); if (!f) { printf("Cannot open %s\n", path); exit(1); }
    char line[256]; int L = -1;
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#') {
            if (strstr(line, "# Q0")) L = 0;
            else if (strstr(line, "# Q1")) L = 1;
            else if (strstr(line, "# Q3")) L = 2;
            else if (strstr(line, "# Q4")) L = 3;
            else if (strstr(line, "# Q5")) L = 4;
            else if (strstr(line, "# Q2")) L = 5;
            continue;
        }
        int a,b,c,d,e;
        if (L >= 0 && sscanf(line, "%d %d %d %d %d", &a,&b,&c,&d,&e) == 5) {
            int u = a*POW5[0]+b*POW5[1]+c*POW5[2]+d*POW5[3]+e;
            add_v(L, u);
        }
    }
    fclose(f);
}

/* Save/restore base state */
static uint8_t base_sel[6][N5];
static int16_t base_occ[6][N5];
static int base_sz[6];
static int base_sel_list[6][500];
static int base_sel_pos[6][N5];
static int base_M;

static void save_base(void) {
    memcpy(base_sel, sel, sizeof(sel));
    memcpy(base_occ, occ, sizeof(occ));
    memcpy(base_sz, sz, sizeof(sz));
    memcpy(base_sel_list, sel_list, sizeof(sel_list));
    memcpy(base_sel_pos, sel_pos, sizeof(sel_pos));
    base_M = cur_M;
}
static void restore_base(void) {
    memcpy(sel, base_sel, sizeof(sel));
    memcpy(occ, base_occ, sizeof(occ));
    memcpy(sz, base_sz, sizeof(sz));
    memcpy(sel_list, base_sel_list, sizeof(sel_list));
    memcpy(sel_pos, base_sel_pos, sizeof(sel_pos));
    cur_M = base_M;
}

int main(int argc, char **argv) {
    const char *in_path = (argc > 1) ? argv[1] : "d8_12143_g6.txt";
    const char *out_path = (argc > 2) ? argv[2] : "best_g6_5d.txt";
    int n_restarts = (argc > 3) ? atoi(argv[3]) : 30;
    int steps = (argc > 4) ? atoi(argv[4]) : 80000;
    init_5d();
    clock_t t0 = clock();

    load_g6(in_path);
    int vm = verify_5d();
    printf("Loaded %s: cur_M=%d verify_M=%d sizes=(%d,%d,%d,%d,%d,%d)\n",
           in_path, cur_M, vm, sz[0],sz[1],sz[2],sz[3],sz[4],sz[5]);
    fflush(stdout);
    if (vm != cur_M) return 1;
    save_base();

    int best_M = cur_M;

    /* First: exact 0-free check across all 6 layers! */
    int free_tot = 0;
    for (int L=0;L<6;L++) for (int u=0;u<N5;u++) if (!sel[L][u] && occ[L][u]==0) free_tot++;
    printf("Exact free vertices across all 6 layers: %d\n", free_tot);

    /* Second: Check ALL 1-insertions with small blocker count (especially Q4(22), Q5(10), Q2(33), Q0(28))! */
    int best_1d = -9999;
    int imp_1 = 0;
    for (int L=0;L<6;L++) {
        for (int u=0;u<N5;u++) {
            if (sel[L][u] || occ[L][u] > 4) continue;
            int d = WT[L];
            for (int s=0;s<DEG;s++) {
                int v = shift_u(u, s);
                for (int t=0;t<NNBR_L[L];t++) { int L2=NBR_L[L][t]; if (sel[L2][v]) d -= WT[L2]; }
            }
            if (d > best_1d) best_1d = d;
            if (d > 0) imp_1++;
        }
    }
    printf("All-16807x6 single-insertion check: best_delta=%d n_positive=%d (t=%.2fs)\n",
           best_1d, imp_1, (double)(clock()-t0)/CLOCKS_PER_SEC);
    fflush(stdout);

    /* Third: Targeted SA / LNS starting from d8_12143's Q0..Q5 (AND keeping small radius around active vertices!) */
    printf("=== Running %d SA restarts x %d steps (weights Q0=28,Q1=5,Q3=5,Q4=22,Q5=10,Q2=33) ===\n",
           n_restarts, steps);
    fflush(stdout);

    /* Pre-allocate rollback buffers */
    int rL[512], rU[512], aL[512], aU[512];

    for (int rest = 0; rest < n_restarts; rest++) {
        restore_base();
        /* On rest > 0, apply a random small kick of 1..5 vertices (biased to Q1, Q3, Q4, Q5, Q0)! */
        if (rest > 0) {
            int nk = 1 + rnd_int(5);
            for (int m=0;m<nk;m++) {
                int L = rnd_int(6);
                if (sz[L] == 0) continue;
                int u = sel_list[L][rnd_int(sz[L])];
                rem_v(L, u);
            }
        }
        double T0 = (rest % 2 == 0) ? 12.0 : 30.0;
        double T1 = 0.5;
        for (int step = 0; step < steps; step++) {
            double frac = (double)step / (double)steps;
            double T = T0 * pow(T1 / T0, frac);
            int rn = 0, an = 0, old_M = cur_M;

            /* Pick a candidate (L, u) biased toward low-occ!
               Fast way: sample around a random existing vertex OR random vertex in Z_7^5! */
            int L, u;
            if (rnd_int(100) < 75) {
                /* Pick near a random existing vertex in some layer! */
                int srcL = rnd_int(6);
                if (sz[srcL] == 0) continue;
                int base_u = sel_list[srcL][rnd_int(sz[srcL])];
                L = NBR_L[srcL][rnd_int(NNBR_L[srcL])];
                u = shift_u(base_u, rnd_int(DEG));
            } else {
                L = rnd_int(6);
                u = rnd_int(N5);
            }
            if (sel[L][u]) continue;
            if (occ[L][u] > 5) continue;

            /* Force-add (L, u), kicking blockers */
            for (int s=0;s<DEG;s++) {
                int v = shift_u(u, s);
                for (int t=0;t<NNBR_L[L];t++) {
                    int L2 = NBR_L[L][t];
                    if (sel[L2][v]) {
                        rem_v(L2, v);
                        if (rn < 512) { rL[rn]=L2; rU[rn]=v; rn++; }
                    }
                }
            }
            add_v(L, u); aL[an]=L; aU[an]=u; an++;

            /* Also try greedily filling a few freed spots near kicked vertices (prioritize high weight!) */
            for (int j=0; j<rn && an<480; j++) {
                int rv = rU[j];
                /* Check a few random shifts around rv in high-weight layers! */
                int tries = (rn <= 3) ? 40 : 16;
                for (int q=0; q<tries && an<480; q++) {
                    int cand = shift_u(rv, rnd_int(DEG));
                    for (int cl_i=0; cl_i<6; cl_i++) {
                        static const int prio[6] = {5, 0, 3, 4, 1, 2};
                        int cL = prio[cl_i];
                        if (!sel[cL][cand] && occ[cL][cand]==0) {
                            add_v(cL, cand);
                            if (an < 512) { aL[an]=cL; aU[an]=cand; an++; }
                            break;
                        }
                    }
                }
            }

            int delta = cur_M - old_M;
            int accept = (delta >= 0);
            if (!accept && delta > -180) {
                if (r01() < exp((double)delta / T)) accept = 1;
            }
            if (accept) {
                if (cur_M > best_M) {
                    int vm2 = verify_5d();
                    if (vm2 == cur_M) {
                        best_M = cur_M;
                        save_g6(out_path, best_M);
                        printf("  *** NEW WORLD RECORD G6-5D: M=%d (+%d over 12143!) sizes=(%d,%d,%d,%d,%d,%d) rest=%d step=%d t=%.2fs ***\n",
                               best_M, best_M - 12143, sz[0],sz[1],sz[2],sz[3],sz[4],sz[5], rest, step,
                               (double)(clock()-t0)/CLOCKS_PER_SEC);
                        fflush(stdout);
                    } else {
                        printf("BUG verify %d != %d\n", vm2, cur_M);
                        return 1;
                    }
                }
            } else {
                for (int i=an-1;i>=0;i--) rem_v(aL[i], aU[i]);
                for (int i=rn-1;i>=0;i--) add_v(rL[i], rU[i]);
            }
        }
        if ((rest + 1) % 5 == 0) {
            printf("  rest %d/%d done | best_M=%d t=%.2fs\n", rest+1, n_restarts, best_M,
                   (double)(clock()-t0)/CLOCKS_PER_SEC);
            fflush(stdout);
        }
    }
    printf("DONE in %.2fs | best_M=%d\n", (double)(clock()-t0)/CLOCKS_PER_SEC, best_M);
    return 0;
}
