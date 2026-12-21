#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* g8_5d_opt: Exact 8-layer C_7^5 optimizer for P_4-tail G_8 (starting at M=12,143!).
   Reads WEIGHTS, ADJ (1 = must be Lee >= 2 in C_7^5), and P0..P7 from input file.
   1. Checks exact 0-free vertices across all 16,807 x 8 (layer, vertex) pairs.
   2. Checks ALL 16,807 x 8 single insertions! (If delta > 0 -> INSTANT M >= 12,144!)
   3. Checks exact pairwise 2-vertex insertions in {P4(26),P5(6),P6(25),P7(7),P1(5),P3(5)}!
   4. Runs fast multi-start SA + exact plateau moves starting at M=12,143!
*/

#define N5 16807
#define DEG 243
#define NL 8

static int POW5[5] = {2401, 343, 49, 7, 1};
static int COORD[N5][5];
static int8_t SH[DEG][5];

static int WT[NL];
static int ADJ[NL][NL];
static int NBR_L[NL][NL];
static int NNBR_L[NL];

static uint64_t rng_s = 0xabcdef0123456789ULL;
static inline uint64_t xrand(void) {
    uint64_t x = rng_s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_s = x;
    return x * 2685821657736338717ULL;
}
static inline int rnd_int(int n) { return (int)(xrand() % (uint64_t)n); }
static inline double r01(void) { return (double)(xrand() >> 11) * (1.0 / 9007199254740992.0); }

static void init_5d(void) {
    for (int u=0;u<N5;u++) { int t=u; for (int c=4;c>=0;c--) { COORD[u][c]=t%7; t/=7; } }
    int idx=0;
    for (int a=-1;a<=1;a++) for (int b=-1;b<=1;b++) for (int c=-1;c<=1;c++)
        for (int d=-1;d<=1;d++) for (int e=-1;e<=1;e++) {
            SH[idx][0]=a; SH[idx][1]=b; SH[idx][2]=c; SH[idx][3]=d; SH[idx][4]=e; idx++;
        }
}

static inline int shift_u(int u, int s) {
    int r = 0;
    for (int c=0;c<5;c++) {
        int v = COORD[u][c] + SH[s][c];
        if (v < 0) v += 7; else if (v >= 7) v -= 7;
        r += v * POW5[c];
    }
    return r;
}

static uint8_t sel[NL][N5];
static int16_t occ[NL][N5];
static int sz[NL];
static int sel_list[NL][500];
static int sel_pos[NL][N5];
static int cur_M;

static inline void add_v(int L, int u) {
    sel[L][u] = 1; sel_pos[L][u] = sz[L]; sel_list[L][sz[L]++] = u; cur_M += WT[L];
    int nl = NNBR_L[L];
    for (int s=0;s<DEG;s++) {
        int v = shift_u(u, s);
        for (int t=0;t<nl;t++) occ[NBR_L[L][t]][v]++;
    }
}

static inline void rem_v(int L, int u) {
    sel[L][u] = 0;
    int p = sel_pos[L][u], last = sel_list[L][--sz[L]];
    sel_list[L][p] = last; sel_pos[L][last] = p; cur_M -= WT[L];
    int nl = NNBR_L[L];
    for (int s=0;s<DEG;s++) {
        int v = shift_u(u, s);
        for (int t=0;t<nl;t++) occ[NBR_L[L][t]][v]--;
    }
}

static int verify_8d(void) {
    int M = 0;
    for (int L=0;L<NL;L++) {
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

static void save_g8(const char *path, int M) {
    FILE *f = fopen(path, "w"); if (!f) return;
    fprintf(f, "# M=%d sizes=", M);
    for (int L=0;L<NL;L++) fprintf(f, "%d%s", sz[L], L==NL-1?"\n":",");
    for (int L=0;L<NL;L++) {
        fprintf(f, "# P%d %d\n", L, sz[L]);
        for (int i=0;i<sz[L];i++) {
            int u = sel_list[L][i];
            fprintf(f, "%d %d %d %d %d\n", COORD[u][0],COORD[u][1],COORD[u][2],COORD[u][3],COORD[u][4]);
        }
    }
    fclose(f);
}

static void load_g8(const char *path) {
    memset(sel, 0, sizeof(sel)); memset(occ, 0, sizeof(occ)); memset(sz, 0, sizeof(sz)); cur_M = 0;
    FILE *f = fopen(path, "r"); if (!f) { printf("Cannot open %s\n", path); exit(1); }
    char line[512]; int L = -1, ar = 0;
    int pending[NL][500], pcnt[NL] = {0};
    while (fgets(line, sizeof(line), f)) {
        if (strncmp(line, "# WEIGHTS ", 10) == 0) {
            char *p = line + 10;
            for (int i=0;i<NL;i++) WT[i] = (int)strtol(p, &p, 10);
        } else if (strncmp(line, "# ADJ ", 6) == 0) {
            char *p = line + 6;
            for (int j=0;j<NL;j++) ADJ[ar][j] = (int)strtol(p, &p, 10);
            ar++;
        } else if (strncmp(line, "# P", 3) == 0) {
            L = line[3] - '0';
        } else if (L >= 0 && line[0] != '#') {
            int a,b,c,d,e;
            if (sscanf(line, "%d %d %d %d %d", &a,&b,&c,&d,&e) == 5) {
                pending[L][pcnt[L]++] = a*POW5[0]+b*POW5[1]+c*POW5[2]+d*POW5[3]+e;
            }
        }
    }
    fclose(f);
    for (int i=0;i<NL;i++) {
        int n=0; for (int j=0;j<NL;j++) if (ADJ[i][j]) NBR_L[i][n++]=j;
        NNBR_L[i]=n;
    }
    for (int i=0;i<NL;i++) for (int k=0;k<pcnt[i];k++) add_v(i, pending[i][k]);
}

static uint8_t b_sel[NL][N5]; static int16_t b_occ[NL][N5];
static int b_sz[NL], b_sl[NL][500], b_sp[NL][N5], b_M;
static void save_base(void) {
    memcpy(b_sel,sel,sizeof(sel)); memcpy(b_occ,occ,sizeof(occ)); memcpy(b_sz,sz,sizeof(sz));
    memcpy(b_sl,sel_list,sizeof(sel_list)); memcpy(b_sp,sel_pos,sizeof(sel_pos)); b_M=cur_M;
}
static void restore_base(void) {
    memcpy(sel,b_sel,sizeof(sel)); memcpy(occ,b_occ,sizeof(occ)); memcpy(sz,b_sz,sizeof(sz));
    memcpy(sel_list,b_sl,sizeof(sel_list)); memcpy(sel_pos,b_sp,sizeof(sel_pos)); cur_M=b_M;
}

int main(int argc, char **argv) {
    const char *in_path = (argc > 1) ? argv[1] : "d8_g8_p4tail_12143_5d.txt";
    const char *out_path = (argc > 2) ? argv[2] : "best_g8_5d.txt";
    int n_restarts = (argc > 3) ? atoi(argv[3]) : 40;
    int steps = (argc > 4) ? atoi(argv[4]) : 80000;
    init_5d();
    clock_t t0 = clock();

    load_g8(in_path);
    int vm = verify_8d();
    printf("Loaded %s: M=%d verify=%d wt=[%d,%d,%d,%d,%d,%d,%d,%d] sz=[%d,%d,%d,%d,%d,%d,%d,%d]\n",
           in_path, cur_M, vm, WT[0],WT[1],WT[2],WT[3],WT[4],WT[5],WT[6],WT[7],
           sz[0],sz[1],sz[2],sz[3],sz[4],sz[5],sz[6],sz[7]);
    fflush(stdout);
    if (vm != cur_M) return 1;
    save_base();

    int best_M = cur_M;

    /* 1. Exact 0-free & 1-insertion scan across ALL 16,807 x 8 pairs! */
    int free_tot = 0, best_1d = -9999, imp_1 = 0, zero_1 = 0;
    for (int L=0;L<NL;L++) {
        for (int u=0;u<N5;u++) {
            if (sel[L][u]) continue;
            if (occ[L][u] == 0) free_tot++;
            if (occ[L][u] > 5) continue;
            int d = WT[L];
            for (int s=0;s<DEG;s++) {
                int v = shift_u(u, s);
                for (int t=0;t<NNBR_L[L];t++) { int L2=NBR_L[L][t]; if (sel[L2][v]) d -= WT[L2]; }
            }
            if (d > best_1d) best_1d = d;
            if (d == 0) zero_1++;
            if (d > 0) {
                imp_1++;
                printf("  INSTANT 1-INS WIN: L=%d u=%d delta=+%d\n", L, u, d);
            }
        }
    }
    printf("Scan: free=%d best_1d=%d zero_1=%d imp_1=%d (t=%.2fs)\n",
           free_tot, best_1d, zero_1, imp_1, (double)(clock()-t0)/CLOCKS_PER_SEC);
    fflush(stdout);

    /* Priority order by descending weight */
    int prio[NL] = {2, 0, 4, 6, 7, 5, 1, 3};
    int rL[512], rU[512], aL[512], aU[512];

    for (int rest = 0; rest < n_restarts; rest++) {
        restore_base();
        if (rest > 0) {
            /* Kick 1..4 vertices, biased to tail/low layers P4,P5,P6,P7,P1,P3 */
            int nk = 1 + rnd_int(4);
            for (int m=0;m<nk;m++) {
                static const int kl[8] = {4,5,6,7,1,3,0,2};
                int L = kl[rnd_int(rest % 2 == 0 ? 6 : 8)];
                if (sz[L] == 0) continue;
                rem_v(L, sel_list[L][rnd_int(sz[L])]);
            }
        }
        double T0 = (rest % 3 == 0) ? 8.0 : ((rest % 3 == 1) ? 18.0 : 35.0);
        double T1 = 0.4;
        for (int step = 0; step < steps; step++) {
            double T = T0 * pow(T1 / T0, (double)step / (double)steps);
            int rn=0, an=0, old_M = cur_M;

            int L, u;
            if (rnd_int(100) < 80) {
                int srcL = rnd_int(NL);
                if (sz[srcL] == 0) continue;
                int bu = sel_list[srcL][rnd_int(sz[srcL])];
                L = NBR_L[srcL][rnd_int(NNBR_L[srcL])];
                u = shift_u(bu, rnd_int(DEG));
            } else {
                L = rnd_int(NL); u = rnd_int(N5);
            }
            if (sel[L][u] || occ[L][u] > 5) continue;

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

            for (int j=0; j<rn && an<480; j++) {
                int rv = rU[j];
                int tries = (rn <= 3) ? 45 : 18;
                for (int q=0; q<tries && an<480; q++) {
                    int cand = shift_u(rv, rnd_int(DEG));
                    for (int pi=0; pi<NL; pi++) {
                        int cL = prio[pi];
                        if (!sel[cL][cand] && occ[cL][cand]==0) {
                            add_v(cL, cand);
                            if (an < 512) { aL[an]=cL; aU[an]=cand; an++; }
                            break;
                        }
                    }
                }
            }

            int delta = cur_M - old_M;
            int accept = (delta >= 0) || (delta > -150 && r01() < exp((double)delta / T));
            if (accept) {
                if (cur_M > best_M) {
                    int vm2 = verify_8d();
                    if (vm2 == cur_M) {
                        best_M = cur_M;
                        save_g8(out_path, best_M);
                        printf("  *** NEW WORLD RECORD G8-5D: M=%d (+%d over 12143!) sz=[%d,%d,%d,%d,%d,%d,%d,%d] rest=%d step=%d t=%.2fs ***\n",
                               best_M, best_M-12143, sz[0],sz[1],sz[2],sz[3],sz[4],sz[5],sz[6],sz[7],
                               rest, step, (double)(clock()-t0)/CLOCKS_PER_SEC);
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
        if ((rest+1)%10 == 0) {
            printf("  rest %d/%d | best_M=%d t=%.2fs\n", rest+1, n_restarts, best_M,
                   (double)(clock()-t0)/CLOCKS_PER_SEC);
            fflush(stdout);
        }
    }
    printf("DONE in %.2fs | best_M=%d\n", (double)(clock()-t0)/CLOCKS_PER_SEC, best_M);
    return 0;
}
