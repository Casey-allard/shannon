#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 343
#define W 6

typedef struct { uint64_t w[W]; } Bits;

static inline void b_zero(Bits *a) { memset(a->w, 0, sizeof(a->w)); }
static inline void b_set(Bits *a, int i) { a->w[i >> 6] |= 1ULL << (i & 63); }
static inline void b_clr(Bits *a, int i) { a->w[i >> 6] &= ~(1ULL << (i & 63)); }
static inline int b_get(const Bits *a, int i) { return (int)((a->w[i >> 6] >> (i & 63)) & 1ULL); }
static inline void b_and(Bits *d, const Bits *a, const Bits *b) { for (int k=0;k<W;k++) d->w[k]=a->w[k]&b->w[k]; }
static inline void b_or(Bits *d, const Bits *a, const Bits *b) { for (int k=0;k<W;k++) d->w[k]=a->w[k]|b->w[k]; }
static inline void b_andnot(Bits *d, const Bits *a, const Bits *b) { for (int k=0;k<W;k++) d->w[k]=a->w[k]&~b->w[k]; }
static inline int b_pop(const Bits *a) { int s=0; for (int k=0;k<W;k++) s+=__builtin_popcountll(a->w[k]); return s; }
static inline int b_empty(const Bits *a) { uint64_t x=0; for (int k=0;k<W;k++) x|=a->w[k]; return x==0; }
static inline int b_to_list(const Bits *a, int *out) {
    int n=0;
    for (int k=0;k<W;k++) { uint64_t x=a->w[k]; while (x) { out[n++]=(k<<6)+__builtin_ctzll(x); x&=x-1; } }
    return n;
}

static Bits ALL, NMASK[N];
static int BC[N][3];
static int NBRS[N][27];
static int NNBRS[N];

static uint64_t rng_s = 0x9e3779b97f4a7c15ULL;
static inline uint64_t xrand(void) {
    uint64_t x = rng_s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_s = x;
    return x * 2685821657736338717ULL;
}
static inline int rnd_int(int n) { return (int)(xrand() % (uint64_t)n); }
static inline double r01(void) { return (double)(xrand() >> 11) * (1.0 / 9007199254740992.0); }

static void init_graph(void) {
    b_zero(&ALL);
    for (int i=0;i<N;i++) {
        b_set(&ALL, i);
        BC[i][0] = i/49; BC[i][1] = (i/7)%7; BC[i][2] = i%7;
    }
    for (int i=0;i<N;i++) {
        b_zero(&NMASK[i]);
        int cnt=0;
        for (int j=0;j<N;j++) {
            int ok=1;
            for (int c=0;c<3;c++) { int d=abs(BC[i][c]-BC[j][c]); if (!(d<=1||d==6)) { ok=0; break; } }
            if (ok) { b_set(&NMASK[i], j); NBRS[i][cnt++]=j; }
        }
        NNBRS[i]=cnt;
    }
}

/* Exact C_5 conflict structure on C_7^3 with weights:
   0: S0 (327) -- adj 1, 2
   1: S1 (315) -- adj 0, 3
   2: S2 (20)  -- adj 0, 4
   3: R  (8)   -- adj 1, 4   (wait: in P4-tail, u in R avoids N[S1], u in B avoids N[S2]!)
   4: B  (8)   -- adj 2, 3
   PLUS isolated P2 (32 * 33 = 1056)!
   NOTE: In P4-tail on G_8, S0 perp S1, S0 perp S2, and I' = R u B avoids N[S1] & N[S2].
   Specifically: R in I' \ N[S1] (maps to P4,P6), B in I' \ N[S2] (maps to P5,P7),
   and vertices in I' \ (N[S1] u N[S2]) map to P5,P6.
   That is IDENTICAL to the C_5 cycle 0-1-3-4-2-0!
*/
static const int WT[5] = {327, 315, 20, 8, 8};
/* Neighbor layers in C_5 (INCLUDING self for same-layer independence!) */
static const int C5_N[5][3] = {
    {0, 1, 2},
    {1, 0, 3},
    {2, 0, 4},
    {3, 1, 4},
    {4, 2, 3},
};

/* State for SA: occ[L][u] = number of selected vertices in N[u] across C5_N[L] */
static uint8_t sel[5][N];
static int16_t occ[5][N];
static int sz[5];
static int cur_score;

static void reset_state(void) {
    memset(sel, 0, sizeof(sel));
    memset(occ, 0, sizeof(occ));
    memset(sz, 0, sizeof(sz));
    cur_score = 1056;
}

static inline void add_v(int L, int u) {
    sel[L][u] = 1;
    sz[L]++;
    cur_score += WT[L];
    for (int t=0;t<3;t++) {
        int L2 = C5_N[L][t];
        for (int j=0;j<27;j++) occ[L2][NBRS[u][j]]++;
    }
}

static inline void rem_v(int L, int u) {
    sel[L][u] = 0;
    sz[L]--;
    cur_score -= WT[L];
    for (int t=0;t<3;t++) {
        int L2 = C5_N[L][t];
        for (int j=0;j<27;j++) occ[L2][NBRS[u][j]]--;
    }
}

static void greedy_fill_all(void) {
    /* Fill in priority order: 0, 1, 2, 3, 4 with random permutation */
    int ord[N];
    for (int i=0;i<N;i++) ord[i]=i;
    for (int L=0;L<5;L++) {
        for (int i=N-1;i>0;i--) { int j=rnd_int(i+1); int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
        for (int i=0;i<N;i++) {
            int u=ord[i];
            if (!sel[L][u] && occ[L][u]==0) add_v(L, u);
        }
    }
}

/* Fill layers {3,4} (R and B) greedily — i.e., pick maximum independent set in free = ALL \ (N[S1]&N[S2]) */
static void greedy_fill_RB(void) {
    int ord[N], n=0;
    for (int u=0;u<N;u++) {
        if ((!sel[3][u] && occ[3][u]==0) || (!sel[4][u] && occ[4][u]==0)) ord[n++]=u;
    }
    for (int i=n-1;i>0;i--) { int j=rnd_int(i+1); int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
    for (int i=0;i<n;i++) {
        int u=ord[i];
        if (!sel[3][u] && occ[3][u]==0) add_v(3, u);
        else if (!sel[4][u] && occ[4][u]==0) add_v(4, u);
    }
}

static int verify_state(void) {
    int s = 1056;
    for (int L=0;L<5;L++) {
        int c=0;
        for (int u=0;u<N;u++) if (sel[L][u]) {
            c++;
            for (int t=0;t<3;t++) {
                int L2 = C5_N[L][t];
                for (int j=0;j<27;j++) {
                    int v = NBRS[u][j];
                    if (L2 == L && v == u) continue;
                    if (sel[L2][v]) return -1;
                }
            }
        }
        if (c != sz[L]) return -2;
        s += c * WT[L];
    }
    return s;
}

static void save_best(const char *path, int score) {
    FILE *f = fopen(path, "w");
    if (!f) return;
    fprintf(f, "# M=%d layers=(%d,%d,%d,%d,%d)\n", score, sz[0], sz[1], sz[2], sz[3], sz[4]);
    const char *names[5] = {"S0", "S1", "S2", "R", "B"};
    for (int L=0;L<5;L++) {
        fprintf(f, "# %s %d\n", names[L], sz[L]);
        for (int u=0;u<N;u++) if (sel[L][u]) fprintf(f, "%d %d %d\n", BC[u][0], BC[u][1], BC[u][2]);
    }
    fclose(f);
}

/* Also save best exact state as a copy */
static uint8_t best_sel[5][N];
static int best_sz[5];
static int global_best = 0;

/* Load an I_33 seed using fast randomized greedy */
static int find_I33(uint8_t out[N], int max_att) {
    int order[N], sl[35];
    uint8_t oc[N];
    for (int a=0;a<max_att;a++) {
        for (int i=0;i<N;i++) order[i]=i;
        for (int i=N-1;i>0;i--) { int j=rnd_int(i+1); int t=order[i]; order[i]=order[j]; order[j]=t; }
        memset(oc, 0, N);
        int k=0;
        for (int i=0;i<N;i++) {
            int u=order[i];
            if (!oc[u]) { sl[k++]=u; for (int j=0;j<27;j++) oc[NBRS[u][j]]++; }
        }
        if (k==33) goto done;
        for (int it=0;it<800;it++) {
            int p=rnd_int(k), u=sl[p]; sl[p]=sl[--k];
            for (int j=0;j<27;j++) oc[NBRS[u][j]]--;
            int fn=0;
            for (int v=0;v<N;v++) if (!oc[v]) order[fn++]=v;
            for (int i=fn-1;i>0;i--) { int j=rnd_int(i+1); int t=order[i]; order[i]=order[j]; order[j]=t; }
            for (int i=0;i<fn;i++) {
                int v=order[i];
                if (!oc[v]) { sl[k++]=v; for (int j=0;j<27;j++) oc[NBRS[v][j]]++; }
            }
            if (k==33) goto done;
        }
    }
    return 0;
done:
    memset(out, 0, N);
    for (int i=0;i<33;i++) out[sl[i]]=1;
    return 1;
}

/* Soft-penalty SA directly on C_7^3 x C_5 with weights [327, 315, 20, 8, 8]!
   WAIT: EVEN BETTER — keep S0 u S1 = I_A (33), S0 u S2 = I_B (33) soft OR hard,
   AND optimize ALL 5 layers with soft edge penalty lambda (conflict-free whenever pen=0)!
   Actually HARD-feasible SA with 1-add/1-rem/2-swap moves + exact R/B repair is super fast!
*/
int main(int argc, char **argv) {
    const char *save_path = (argc > 1) ? argv[1] : "best_c5_p4tail.txt";
    int n_restarts = (argc > 2) ? atoi(argv[2]) : 200;
    init_graph();
    clock_t t0 = clock();

    /* Hard-feasible + penalty-based SA with exact I_33 seeding AND from-scratch restarts!
       Key move types:
       1. Transfer u between S0 <-> S1 or S0 <-> S2 (maintains |S0|+|S1|=33!)
       2. Replace a small set of vertices in S1, S2, R, B (destroy & greedy-refill)
       3. Soft-penalty SA on (S0, S1, S2, R, B) where pen = sum over edges!
       4. Exact S1,S2 swap: remove a conflicting pair of vertices in {S0,S1,S2,R,B} and force-add (L, u)!
    */
    printf("=== c5_p4tail_opt: C_7^3 x C_5 [327,315,20,8,8] + 1056 (restarts=%d) ===\n", n_restarts);
    fflush(stdout);

    int hits_12143 = 0, hits_gt_12143 = 0;
    for (int rest = 0; rest < n_restarts; rest++) {
        reset_state();
        /* Strategy A (even restarts): Seed S0 u S1 = I_33, choose random k in [1..12] for S1, fill S2, R, B */
        if (rest % 3 == 0) {
            uint8_t I[N];
            if (find_I33(I, 10)) {
                int pts[33], np=0;
                for (int u=0;u<N;u++) if (I[u]) pts[np++]=u;
                /* Shuffle pts, put first k in S1, rest in S0 */
                for (int i=np-1;i>0;i--) { int j=rnd_int(i+1); int t=pts[i]; pts[i]=pts[j]; pts[j]=t; }
                int k1 = 1 + rnd_int(14); /* 1..14! */
                if (rest % 6 == 0) k1 = 3 + rnd_int(8); /* focus 3..10 (12143 uses 5!) */
                for (int i=0;i<k1;i++) add_v(1, pts[i]);
                for (int i=k1;i<np;i++) add_v(0, pts[i]);
                /* Fill S2 greedily (usually fills ~k1) */
                greedy_fill_all();
            } else {
                greedy_fill_all();
            }
        } else if (rest % 3 == 1) {
            /* Strategy B: Seed I' = R u B = I_33 first! Then split R/B randomly, then fill S0, S1, S2! */
            uint8_t I[N];
            if (find_I33(I, 10)) {
                int pts[33], np=0;
                for (int u=0;u<N;u++) if (I[u]) pts[np++]=u;
                int probR = 20 + rnd_int(61); /* 20%..80% */
                for (int i=0;i<np;i++) {
                    if (rnd_int(100) < probR) add_v(3, pts[i]);
                    else add_v(4, pts[i]);
                }
                greedy_fill_all();
            } else {
                greedy_fill_all();
            }
        } else {
            /* Strategy C: Pure random feasible start with random layer priority! */
            int perm[5] = {0,1,2,3,4};
            for (int i=4;i>0;i--) { int j=rnd_int(i+1); int t=perm[i]; perm[i]=perm[j]; perm[j]=t; }
            int ord[N]; for (int i=0;i<N;i++) ord[i]=i;
            for (int pi=0;pi<5;pi++) {
                int L = perm[pi];
                for (int i=N-1;i>0;i--) { int j=rnd_int(i+1); int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
                for (int i=0;i<N;i++) if (!sel[L][ord[i]] && occ[L][ord[i]]==0) add_v(L, ord[i]);
            }
        }

        /* Now run HARD-feasible Guided/Simulated Annealing (force-insert + kick conflicts + greedy refill)! */
        /* Note: maintain soft penalty? NO! Force-insert (L,u), remove all conflicting vertices, refill greedily!
           To jump across the 315/327 energy barriers (like moving a vertex from S0 -> S1 -> R),
           we use a small temperature on the score + ALSO allow explicit S0<->S1, S1<->S2, R<->B moves!
        */
        int local_best = cur_score;
        uint8_t lbest_sel[5][N];
        int lbest_sz[5];
        memcpy(lbest_sel, sel, sizeof(sel));
        memcpy(lbest_sz, sz, sizeof(sz));

        /* Penalty-based SA state: allow overlaps temporarily with penalty! Actually let's use SOFT weights:
           maximize score - pen_weight * (#conflicts), with pen_weight ramping up, THEN repair!
           Wait: force-insert + refill with Metropolis on SA score is WAY cleaner for small C7^3 x C5! */
        double T0 = 45.0, T1 = 0.8;
        int steps = 18000;
        /* Wait: scale WT for SA so S0<->S1 moves (12) and R/B moves (8) mix smoothly with S2 (20)! */
        for (int step = 0; step < steps; step++) {
            double frac = (double)step / (double)steps;
            double T = T0 * pow(T1 / T0, frac);

            /* Save backup of removed vertices for fast rollback */
            int rL[64], rU[64], rn = 0;
            int aL[64], aU[64], an = 0;
            int old_score = cur_score;

            int mv = rnd_int(100);
            if (mv < 55) {
                /* Move 1: Pick a random (L, u) not selected, force-insert it, kick conflicts, greedily refill! */
                int L;
                int x = rnd_int(100);
                if (x < 25) L = 0;
                else if (x < 45) L = 1;
                else if (x < 65) L = 2;
                else if (x < 82) L = 3;
                else L = 4;
                int u = rnd_int(N);
                if (sel[L][u]) continue;
                /* Kick all conflicting (L2, v) */
                for (int t=0;t<3;t++) {
                    int L2 = C5_N[L][t];
                    for (int j=0;j<27;j++) {
                        int v = NBRS[u][j];
                        if (sel[L2][v]) {
                            rem_v(L2, v);
                            if (rn < 64) { rL[rn]=L2; rU[rn]=v; rn++; }
                        }
                    }
                }
                add_v(L, u);
                if (an < 64) { aL[an]=L; aU[an]=u; an++; }
                /* Refill freed spots greedily in random order weighted toward high weight! */
                int fL[40], fU[40], fn = 0;
                for (int t=0;t<3;t++) {
                    int L2 = C5_N[L][t];
                    for (int j=0;j<rn;j++) {
                        int rv = rU[j];
                        for (int k=0;k<27;k++) {
                            int cand = NBRS[rv][k];
                            if (!sel[L2][cand] && occ[L2][cand]==0 && fn < 40) {
                                /* Avoid dup */
                                int dup = 0;
                                for (int q=0;q<fn;q++) if (fL[q]==L2 && fU[q]==cand) { dup=1; break; }
                                if (!dup) { fL[fn]=L2; fU[fn]=cand; fn++; }
                            }
                        }
                    }
                }
                /* Also check random R/B vertices when kicking S1/S2 */
                if (L == 1 || L == 2) {
                    int lrb = (L == 1) ? 3 : 4;
                    for (int v=0;v<N && an<60;v++) if (!sel[lrb][v] && occ[lrb][v]==0) {
                        add_v(lrb, v); aL[an]=lrb; aU[an]=v; an++;
                    }
                }
                /* Try filling in descending weight order (randomized ties) */
                for (int i=fn-1;i>0;i--) { int j=rnd_int(i+1); int tl=fL[i],tu=fU[i]; fL[i]=fL[j];fU[i]=fU[j];fL[j]=tl;fU[j]=tu; }
                for (int pass=0; pass<2; pass++) {
                    for (int i=0;i<fn && an<60;i++) {
                        int fl=fL[i], fu=fU[i];
                        if (pass==0 && fl >= 3) continue;
                        if (pass==1 && fl < 3) continue;
                        if (!sel[fl][fu] && occ[fl][fu]==0) {
                            add_v(fl, fu); aL[an]=fl; aU[an]=fu; an++;
                        }
                    }
                }
            } else if (mv < 80) {
                /* Move 2: Specifically swap a vertex u in S0 -> S1 (and fill S2, R, B) OR S1 -> S0 (kick S2, fill)! */
                int dir = rnd_int(2);
                if (dir == 0 && sz[0] > 0) {
                    /* Pick random u in S0, move to S1 */
                    int pick = rnd_int(sz[0]), u = -1;
                    for (int i=0;i<N;i++) if (sel[0][i]) { if (pick-- == 0) { u=i; break; } }
                    rem_v(0, u); rL[rn]=0; rU[rn]=u; rn++;
                    /* Kick R conflicts with u */
                    for (int j=0;j<27;j++) {
                        int v = NBRS[u][j];
                        if (sel[3][v]) { rem_v(3, v); if (rn<64) { rL[rn]=3; rU[rn]=v; rn++; } }
                    }
                    add_v(1, u); aL[an]=1; aU[an]=u; an++;
                    /* Try filling S2 and B near u */
                    for (int j=0;j<27 && an<60;j++) {
                        int v = NBRS[u][j];
                        if (!sel[2][v] && occ[2][v]==0) { add_v(2, v); aL[an]=2; aU[an]=v; an++; }
                        if (!sel[4][v] && occ[4][v]==0) { add_v(4, v); aL[an]=4; aU[an]=v; an++; }
                    }
                } else if (sz[1] > 0) {
                    /* Move u from S1 -> S0 (kicks S2 conflicts, opens R!) */
                    int pick = rnd_int(sz[1]), u = -1;
                    for (int i=0;i<N;i++) if (sel[1][i]) { if (pick-- == 0) { u=i; break; } }
                    rem_v(1, u); rL[rn]=1; rU[rn]=u; rn++;
                    for (int j=0;j<27;j++) {
                        int v = NBRS[u][j];
                        if (sel[2][v]) { rem_v(2, v); if (rn<64) { rL[rn]=2; rU[rn]=v; rn++; } }
                    }
                    add_v(0, u); aL[an]=0; aU[an]=u; an++;
                    for (int j=0;j<27 && an<60;j++) {
                        int v = NBRS[u][j];
                        if (!sel[3][v] && occ[3][v]==0) { add_v(3, v); aL[an]=3; aU[an]=v; an++; }
                        if (!sel[4][v] && occ[4][v]==0) { add_v(4, v); aL[an]=4; aU[an]=v; an++; }
                    }
                } else continue;
            } else {
                /* Move 3: Flip R <-> B or swap a random R/B vertex for two free R/B vertices! */
                int lr = (rnd_int(2) == 0) ? 3 : 4;
                if (sz[lr] == 0) continue;
                int pick = rnd_int(sz[lr]), u = -1;
                for (int i=0;i<N;i++) if (sel[lr][i]) { if (pick-- == 0) { u=i; break; } }
                rem_v(lr, u); rL[rn]=lr; rU[rn]=u; rn++;
                int added = 0;
                for (int j=0;j<27 && an<60;j++) {
                    int v = NBRS[u][j];
                    if (v == u) continue;
                    int fl = (rnd_int(2) == 0) ? 3 : 4;
                    if (!sel[fl][v] && occ[fl][v]==0) { add_v(fl, v); aL[an]=fl; aU[an]=v; an++; added++; }
                    else if (!sel[7-fl][v] && occ[7-fl][v]==0) { add_v(7-fl, v); aL[an]=7-fl; aU[an]=v; an++; added++; }
                }
                if (!added) {
                    /* Try filling 0,1,2 near u too! */
                    for (int j=0;j<27 && an<60;j++) {
                        int v = NBRS[u][j];
                        int target = (lr == 3) ? 1 : 2;
                        if (!sel[target][v] && occ[target][v]==0) { add_v(target, v); aL[an]=target; aU[an]=v; an++; }
                    }
                }
            }

            /* Accept or rollback */
            int delta = cur_score - old_score;
            int accept = (delta >= 0);
            if (!accept && delta > -400) {
                double p = exp((double)delta / T);
                if (r01() < p) accept = 1;
            }
            if (accept) {
                if (cur_score > local_best) {
                    local_best = cur_score;
                    memcpy(lbest_sel, sel, sizeof(sel));
                    memcpy(lbest_sz, sz, sizeof(sz));
                    if (cur_score > global_best) {
                        int vs = verify_state();
                        if (vs == cur_score) {
                            global_best = cur_score;
                            memcpy(best_sel, sel, sizeof(sel));
                            memcpy(best_sz, sz, sizeof(sz));
                            save_best(save_path, global_best);
                            printf("  NEW GLOBAL BEST: M=%d layers=(%d,%d,%d,%d,%d) rest=%d step=%d t=%.2fs\n",
                                   global_best, sz[0], sz[1], sz[2], sz[3], sz[4], rest, step,
                                   (double)(clock()-t0)/CLOCKS_PER_SEC);
                            fflush(stdout);
                        } else {
                            printf("BUG verify=%d != cur=%d\n", vs, cur_score);
                            return 1;
                        }
                    }
                }
            } else {
                /* Rollback in reverse! */
                for (int i=an-1;i>=0;i--) rem_v(aL[i], aU[i]);
                for (int i=rn-1;i>=0;i--) add_v(rL[i], rU[i]);
            }
        }
        /* Final exact greedy polish on local_best */
        memcpy(sel, lbest_sel, sizeof(sel));
        memcpy(sz, lbest_sz, sizeof(sz));
        memset(occ, 0, sizeof(occ));
        cur_score = 1056;
        for (int L=0;L<5;L++) for (int u=0;u<N;u++) if (sel[L][u]) {
            cur_score += WT[L];
            for (int t=0;t<3;t++) for (int j=0;j<27;j++) occ[C5_N[L][t]][NBRS[u][j]]++;
        }
        greedy_fill_all();
        if (cur_score >= 12143) hits_12143++;
        if (cur_score > 12143) hits_gt_12143++;
        if (cur_score > global_best && verify_state() == cur_score) {
            global_best = cur_score;
            save_best(save_path, global_best);
            printf("  NEW GLOBAL BEST (polish): M=%d layers=(%d,%d,%d,%d,%d) rest=%d\n",
                   global_best, sz[0], sz[1], sz[2], sz[3], sz[4], rest);
            fflush(stdout);
        }
        if ((rest + 1) % 25 == 0) {
            printf("  progress %d/%d: global_best=%d hits>=12143=%d hits>12143=%d t=%.2fs\n",
                   rest+1, n_restarts, global_best, hits_12143, hits_gt_12143,
                   (double)(clock()-t0)/CLOCKS_PER_SEC);
            fflush(stdout);
        }
    }
    printf("DONE in %.2fs | global_best=%d | hits>=12143=%d | hits>12143=%d\n",
           (double)(clock()-t0)/CLOCKS_PER_SEC, global_best, hits_12143, hits_gt_12143);
    return 0;
}
