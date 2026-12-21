#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

/* p4tail_altopt: Ultra-fast 3-way alternating P_4-tail I' optimizer on C_7^3 x G_8!
   Exact invariant:
     S0, S1, S2, Ip in I(C_7^3)
     S0 perp S1, S0 perp S2
     Ip cap (N[S1] cap N[S2]) == empty
   Exact objective:
     M = 1056 + 327|S0| + 315|S1| + 20|S2| + 8|Ip|
   Alternating exact updates (ALL monotonically feasible!):
     (1) Fix (S0, S1, S2) -> Ip = MIS(Z_7^3 \ (N[S1] cap N[S2]))
     (2) Fix (S0, S1, Ip) -> S2 = MIS(Z_7^3 \ (N[S0] cup N[N[S1] cap Ip]))
     (3) Fix (S0, S2, Ip) -> S1 = MIS(Z_7^3 \ (N[S0] cup N[N[S2] cap Ip]))
     (4) Fix (S1, S2, Ip) -> S0 = MIS(Z_7^3 \ (N[S1] cup N[S2]))
   Also tests:
     - Starting from I' = I_33 and random partition I' = R u B (so S1 avoids N[B], S2 avoids N[R])!
     - Starting from I_A = S0 u S1 = I_33 with localized S1 balls (k = 1..15) and random S2!
     - Starting from exact d8_12143 (S0, S1, S2, Ip) with randomized 1..3-vertex kicks!
   Wait: ALSO checks ALL exact G_8 witnesses by saving (S0, S1, S2, Ip, I33)!
   WAIT A SECOND: For G_8 from d7_3686, P2(32) takes I_33 (+1056), and:
     S4 = Ip cap (F1 \ F2), S5 = Ip cap F2, S6 = Ip cap F1, S7 = Ip cap (F2 \ F1).
   So ANY feasible (S0, S1, S2, Ip) gives a ZERO-CONFLICT d=8 witness of exact size M!
*/

#define N 343
#define W 6

typedef struct { uint64_t w[W]; } Bits;
static inline void b_zero(Bits *a) { memset(a->w, 0, sizeof(a->w)); }
static inline void b_set(Bits *a, int i) { a->w[i>>6] |= 1ULL << (i&63); }
static inline void b_clr(Bits *a, int i) { a->w[i>>6] &= ~(1ULL << (i&63)); }
static inline int b_get(const Bits *a, int i) { return (int)((a->w[i>>6] >> (i&63)) & 1ULL); }
static inline void b_and(Bits *d, const Bits *a, const Bits *b) { for (int k=0;k<W;k++) d->w[k]=a->w[k]&b->w[k]; }
static inline void b_or(Bits *d, const Bits *a, const Bits *b) { for (int k=0;k<W;k++) d->w[k]=a->w[k]|b->w[k]; }
static inline void b_andnot(Bits *d, const Bits *a, const Bits *b) { for (int k=0;k<W;k++) d->w[k]=a->w[k]&~b->w[k]; }
static inline int b_pop(const Bits *a) { int s=0; for (int k=0;k<W;k++) s+=__builtin_popcountll(a->w[k]); return s; }
static inline int b_eq(const Bits *a, const Bits *b) { for (int k=0;k<W;k++) if (a->w[k]!=b->w[k]) return 0; return 1; }
static inline int b_to_list(const Bits *a, int *out) {
    int n=0; for (int k=0;k<W;k++) { uint64_t x=a->w[k]; while (x) { out[n++]=(k<<6)+__builtin_ctzll(x); x&=x-1; } } return n;
}

static Bits ALL, NMASK[N];
static int BC[N][3], NBRS[N][27];
static uint64_t rng_s = 0xcafebabe13579bdfULL;
static inline uint64_t xrand(void) {
    uint64_t x = rng_s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_s = x;
    return x * 2685821657736338717ULL;
}
static inline int rnd_int(int n) { return (int)(xrand() % (uint64_t)n); }

static void init_graph(void) {
    b_zero(&ALL);
    for (int i=0;i<N;i++) { b_set(&ALL, i); BC[i][0]=i/49; BC[i][1]=(i/7)%7; BC[i][2]=i%7; }
    for (int i=0;i<N;i++) {
        b_zero(&NMASK[i]); int c=0;
        for (int j=0;j<N;j++) {
            int ok=1;
            for (int k=0;k<3;k++) { int d=abs(BC[i][k]-BC[j][k]); if (!(d<=1||d==6)) { ok=0; break; } }
            if (ok) { b_set(&NMASK[i], j); NBRS[i][c++]=j; }
        }
    }
}

static inline void union_nmask(const Bits *s, Bits *out) {
    b_zero(out);
    for (int k=0;k<W;k++) {
        uint64_t x = s->w[k];
        while (x) {
            int u = (k<<6) + __builtin_ctzll(x);
            for (int j=0;j<W;j++) out->w[j] |= NMASK[u].w[j];
            x &= x - 1;
        }
    }
}

/* Fast tabu 1->1 plateau MIS on induced subgraph `sub` */
static int tabu_mis(const Bits *sub, int target, int max_iters, Bits *out_set, const Bits *seed_opt) {
    int fv[N], fn = b_to_list(sub, fv);
    if (fn == 0) { if (out_set) b_zero(out_set); return 0; }
    uint8_t in_f[N]; memset(in_f, 0, N);
    for (int i=0;i<fn;i++) in_f[fv[i]] = 1;
    int ind_n[N][27], ind_deg[N];
    for (int i=0;i<fn;i++) {
        int u=fv[i], d=0;
        for (int j=0;j<27;j++) { int v=NBRS[u][j]; if (v!=u && in_f[v]) ind_n[u][d++]=v; }
        ind_deg[u]=d;
    }
    uint8_t sel[N]; int16_t occ[N]; int tabu[N];
    int c1[N], fbuf[N], c2[N];
    int best_sz = 0; Bits best_b; b_zero(&best_b);
    int n_st = seed_opt ? 2 : 1;
    int per_it = max_iters / n_st;
    for (int st = 0; st < n_st; st++) {
        memset(sel, 0, N); memset(occ, 0, N*sizeof(int16_t)); memset(tabu, 0, N*sizeof(int));
        int sz = 0;
        if (st == 0 && seed_opt) {
            for (int i=0;i<fn;i++) {
                int u = fv[i];
                if (b_get(seed_opt, u) && occ[u]==0) {
                    sel[u]=1; sz++;
                    for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
                }
            }
        }
        for (int i=fn-1;i>0;i--) { int j=rnd_int(i+1); int t=fv[i]; fv[i]=fv[j]; fv[j]=t; }
        for (int i=0;i<fn;i++) {
            int u = fv[i];
            if (!sel[u] && occ[u]==0) {
                sel[u]=1; sz++;
                for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
            }
        }
        if (sz > best_sz) {
            best_sz = sz; b_zero(&best_b);
            for (int i=0;i<fn;i++) if (sel[fv[i]]) b_set(&best_b, fv[i]);
            if (best_sz >= target) goto done;
        }
        int stag = 0, local_b = sz;
        for (int it = 1; it <= per_it; it++) {
            int z = 0;
            for (int i=0;i<fn;i++) { int u=fv[i]; if (!sel[u] && occ[u]==0) fbuf[z++]=u; }
            if (z) {
                for (int i=z-1;i>0;i--) { int j=rnd_int(i+1); int t=fbuf[i]; fbuf[i]=fbuf[j]; fbuf[j]=t; }
                for (int i=0;i<z;i++) {
                    int u=fbuf[i];
                    if (!sel[u] && occ[u]==0) {
                        sel[u]=1; sz++;
                        for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
                    }
                }
            }
            if (sz > local_b) { local_b=sz; stag=0; } else stag++;
            if (sz > best_sz) {
                best_sz=sz; b_zero(&best_b);
                for (int i=0;i<fn;i++) if (sel[fv[i]]) b_set(&best_b, fv[i]);
                if (best_sz >= target) goto done;
            }
            if (stag < 1000) {
                int n1=0;
                for (int i=0;i<fn;i++) { int u=fv[i]; if (!sel[u] && occ[u]==1 && tabu[u]<=it) c1[n1++]=u; }
                if (n1) {
                    int u=c1[rnd_int(n1)], blk=-1;
                    for (int j=0;j<ind_deg[u];j++) if (sel[ind_n[u][j]]) { blk=ind_n[u][j]; break; }
                    if (blk>=0) {
                        sel[blk]=0; sz--; for (int j=0;j<ind_deg[blk];j++) occ[ind_n[blk][j]]--;
                        sel[u]=1; sz++; for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
                        tabu[blk]=it+4+rnd_int(7);
                        continue;
                    }
                }
            }
            if (stag >= 1000) {
                int rk = 2 + rnd_int(3);
                for (int m=0;m<rk && sz>0;m++) {
                    int p=rnd_int(sz);
                    for (int i=0;i<fn;i++) if (sel[fv[i]] && p--==0) {
                        int v=fv[i]; sel[v]=0; sz--; for (int j=0;j<ind_deg[v];j++) occ[ind_n[v][j]]--;
                        tabu[v]=it+6; break;
                    }
                }
                stag=0; continue;
            }
            int n2=0;
            for (int i=0;i<fn;i++) { int u=fv[i]; if (!sel[u] && occ[u]==2 && tabu[u]<=it) c2[n2++]=u; }
            if (n2) {
                int u=c2[rnd_int(n2)];
                for (int j=0;j<ind_deg[u];j++) {
                    int v=ind_n[u][j];
                    if (sel[v]) { sel[v]=0; sz--; for (int k=0;k<ind_deg[v];k++) occ[ind_n[v][k]]--; tabu[v]=it+5+rnd_int(5); }
                }
                sel[u]=1; sz++; for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
            } else {
                int u=fv[rnd_int(fn)];
                if (!sel[u]) {
                    for (int j=0;j<ind_deg[u];j++) {
                        int v=ind_n[u][j];
                        if (sel[v]) { sel[v]=0; sz--; for (int k=0;k<ind_deg[v];k++) occ[ind_n[v][k]]--; tabu[v]=it+6; }
                    }
                    sel[u]=1; sz++; for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
                }
            }
        }
    }
done:
    if (out_set) *out_set = best_b;
    return best_sz;
}

static int verify_indep(const Bits *s) {
    int lst[N], n = b_to_list(s, lst);
    for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) if (b_get(&NMASK[lst[i]], lst[j])) return 0;
    return 1;
}

static int verify_all(const Bits *S0, const Bits *S1, const Bits *S2, const Bits *Ip, const Bits *I33) {
    Bits U, N1, N2, inter, bad;
    b_or(&U, S0, S1); if (!verify_indep(&U)) return 0;
    b_or(&U, S0, S2); if (!verify_indep(&U)) return 0;
    if (!verify_indep(Ip) || !verify_indep(I33)) return 0;
    union_nmask(S1, &N1); union_nmask(S2, &N2); b_and(&inter, &N1, &N2); b_and(&bad, Ip, &inter);
    return b_pop(&bad) == 0;
}

static inline int calc_M(const Bits *S0, const Bits *S1, const Bits *S2, const Bits *Ip) {
    return 1056 + 327*b_pop(S0) + 315*b_pop(S1) + 20*b_pop(S2) + 8*b_pop(Ip);
}

static void save_rec(const char *path, int M, const Bits *S0, const Bits *S1, const Bits *S2, const Bits *Ip, const Bits *I33) {
    FILE *f = fopen(path, "w"); if (!f) return;
    int lst[N], n;
    fprintf(f, "# M=%d S0=%d S1=%d S2=%d Ip=%d I33=%d\n", M, b_pop(S0), b_pop(S1), b_pop(S2), b_pop(Ip), b_pop(I33));
    const char *nm[5] = {"S0","S1","S2","Ip","I33"};
    const Bits *bs[5] = {S0,S1,S2,Ip,I33};
    for (int t=0;t<5;t++) {
        n = b_to_list(bs[t], lst);
        fprintf(f, "# %s %d\n", nm[t], n);
        for (int i=0;i<n;i++) fprintf(f, "%d %d %d\n", BC[lst[i]][0], BC[lst[i]][1], BC[lst[i]][2]);
    }
    fclose(f);
}

/* Given I_33 pool, run exact 3-way alternating optimization on (S0, S1, S2, Ip)! */
static int find_I33(Bits *out) {
    for (int a=0;a<4;a++) if (tabu_mis(&ALL, 33, 25000, out, NULL) == 33) return 1;
    return 0;
}

/* Weighted exact MIS on a small set `sub` using tabu with weights w1 (prefer S0) */
static int weighted_mis_S0S1(const Bits *avail_no_S0, const Bits *S0, const Bits *N_BAD2, Bits *out_S1, int tgt) {
    Bits sub; b_andnot(&sub, avail_no_S0, N_BAD2);
    return tabu_mis(&sub, tgt, 4000, out_S1, NULL);
}

int main(int argc, char **argv) {
    const char *save_path = (argc > 1) ? argv[1] : "best_altopt.txt";
    int n_trials = (argc > 2) ? atoi(argv[2]) : 2500;
    init_graph();
    clock_t t0 = clock();

    /* Pre-generate a diverse pool of 40 distinct I_33 sets! */
    Bits pool[40]; int npool = 0;
    for (int t=0; t<100 && npool<40; t++) {
        Bits I;
        if (!find_I33(&I)) continue;
        int dup = 0;
        for (int j=0;j<npool;j++) if (b_eq(&pool[j], &I)) { dup=1; break; }
        if (!dup) pool[npool++] = I;
    }
    printf("Pool: %d distinct I_33 sets in %.2fs\n", npool, (double)(clock()-t0)/CLOCKS_PER_SEC);
    fflush(stdout);

    Bits I33_ref = pool[0];
    int best_M = 12111;
    int hist_M[20] = {0}; /* counts for M = 12111 + 8*i */
    int hits_ge_12143 = 0, hits_ge_12144 = 0;

    /* Strategy 1: I'-FIRST!! Pick Ip = pool[pi] (size 33!!).
       We want S0, S1, S2 with |S0|+|S1|=33, |S0|+|S2|=33, |S0| <= 28 (so M >= 12151!!).
       Partition Ip = R u B via a spatial cut (plane/ball/slab/random) so R and B are compact!
       Then S1 subset Z_7^3 \ N[B], S2 subset Z_7^3 \ N[R], and S0 subset Z_7^3 \ (N[S1] u N[S2])!
       Actually EQUIVALENTLY: choose S0 first? No — pick ANY I_A in pool, split I_A = S0 u S1 (|S0| in 20..28, |S1| in 5..13),
       then alternate:
         (a) Ip <- MIS(Z_7^3 \ (N[S1] cap N[S2]))
         (b) S2 <- MIS(Z_7^3 \ (N[S0] cup N[N[S1] cap Ip]))
         (c) S1 <- MIS(Z_7^3 \ (N[S0] cup N[N[S2] cap Ip]))
         (d) S0 <- MIS(Z_7^3 \ (N[S1] cup N[S2]))
    */
    printf("=== Running %d 3-way alternating trials (Mode A: I'-first, Mode B: S0/S1-first) ===\n", n_trials);
    fflush(stdout);

    for (int tr = 0; tr < n_trials; tr++) {
        Bits S0, S1, S2, Ip, N0, N1, N2, inter, free_b, bad, nbad, sub;
        if (tr % 3 == 0) {
            /* Mode A: I'-first with spatial cut! */
            Ip = pool[rnd_int(npool)];
            int pts[33]; b_to_list(&Ip, pts);
            /* Choose a random spatial subset B of size b in [4..16] */
            int b_tgt = 4 + rnd_int(13);
            int ax = rnd_int(3), val = rnd_int(7);
            int mode = rnd_int(3);
            int idx[33], dist[33];
            int anc = pts[rnd_int(33)];
            for (int i=0;i<33;i++) {
                idx[i] = i;
                if (mode == 0) {
                    int ds = 0;
                    for (int c=0;c<3;c++) { int df=abs(BC[pts[i]][c]-BC[anc][c]); if(df>3) df=7-df; ds+=df*df; }
                    dist[i] = ds * 10 + rnd_int(10);
                } else if (mode == 1) {
                    int df = abs(BC[pts[i]][ax] - val); if (df>3) df=7-df;
                    dist[i] = df * 10 + rnd_int(10);
                } else {
                    dist[i] = rnd_int(1000);
                }
            }
            for (int i=0;i<33;i++) for (int j=i+1;j<33;j++) if (dist[idx[j]]<dist[idx[i]]) { int t=idx[i];idx[i]=idx[j];idx[j]=t; }
            Bits B, R; b_zero(&B); b_zero(&R);
            for (int i=0;i<b_tgt;i++) b_set(&B, pts[idx[i]]);
            for (int i=b_tgt;i<33;i++) b_set(&R, pts[idx[i]]);
            /* S0 u S1 avoids N[B]? NO: S1 avoids N[B], S2 avoids N[R], S0 avoids N[S1] u N[S2]!
               First pick S1 = MIS(Z_7^3 \ N[B])? Wait: if we pick S0 u S1 = I_33 first, we want |S0|+|S1|=33!
               Instead, pick S0 = subset of Z_7^3 avoiding N[B] u N[R]? That's empty!
               Better: pick S0 as a MIS of a BIG chunk, NO: just pick S1 in Z_7^3 \ N[B] (small!) or S0 in Z_7^3!
               Specifically: pick random I_A = pool[j], put S1 = I_A \ N[B], wait S0 can overlap N[B]!
               SO: pick I_A = pool[j], let S0 = I_A cap N[B] (NO, S0 must not conflict with S1!),
               Wait: S1 MUST be inside I_A \ N[B], AND S2 inside Z_7^3 \ (N[S0] u N[R])!
               Let S1 = I_A \ N[B], S0 = I_A \ S1 = I_A cap N[B]! That guarantees |S0|+|S1| = 33 AND S1 perp B! */
            Bits NB, NR;
            union_nmask(&B, &NB); union_nmask(&R, &NR);
            Bits IA = pool[rnd_int(npool)];
            b_andnot(&S1, &IA, &NB);
            b_andnot(&S0, &IA, &S1);
            if (b_pop(&S1) == 0 || b_pop(&S1) > 20) continue;
            /* Now solve S2 = MIS(Z_7^3 \ (N[S0] u N[R]))! */
            union_nmask(&S0, &N0);
            b_or(&sub, &N0, &NR);
            b_andnot(&sub, &ALL, &sub);
            tabu_mis(&sub, b_pop(&S1), 5000, &S2, NULL);
        } else {
            /* Mode B: Pick I_A = pool[i], localize S1 (ball/slab of size k in 2..16),
               pick S2 in Z_7^3 \ N[S0] of size k, then 3-way alternate! */
            Bits IA = pool[rnd_int(npool)];
            int pts[33]; b_to_list(&IA, pts);
            int k = 2 + rnd_int(14); /* 2..15 */
            int anc = pts[rnd_int(33)];
            int idx[33], dist[33];
            int mode = rnd_int(3), ax = rnd_int(3), val = rnd_int(7);
            for (int i=0;i<33;i++) {
                idx[i]=i;
                if (mode == 0) {
                    int ds=0;
                    for (int c=0;c<3;c++) { int df=abs(BC[pts[i]][c]-BC[anc][c]); if(df>3) df=7-df; ds+=df*df; }
                    dist[i]=ds*10 + rnd_int(10);
                } else if (mode == 1) {
                    int df=abs(BC[pts[i]][ax]-val); if(df>3) df=7-df;
                    dist[i]=df*10 + rnd_int(10);
                } else {
                    dist[i]=rnd_int(1000);
                }
            }
            for (int i=0;i<33;i++) for (int j=i+1;j<33;j++) if (dist[idx[j]]<dist[idx[i]]) { int t=idx[i];idx[i]=idx[j];idx[j]=t; }
            b_zero(&S1);
            for (int i=0;i<k;i++) b_set(&S1, pts[idx[i]]);
            b_andnot(&S0, &IA, &S1);
            union_nmask(&S0, &N0);
            b_andnot(&sub, &ALL, &N0);
            tabu_mis(&sub, k, 2000, &S2, NULL);
            /* Move common S1 & S2 into S0 */
            Bits com; b_and(&com, &S1, &S2);
            if (b_pop(&com) > 0) {
                b_or(&S0, &S0, &com);
                b_andnot(&S1, &S1, &com);
                b_andnot(&S2, &S2, &com);
            }
            if (b_pop(&S1) == 0 || b_pop(&S2) == 0) continue;
            /* Compute initial Ip */
            union_nmask(&S1, &N1); union_nmask(&S2, &N2);
            b_and(&inter, &N1, &N2); b_andnot(&free_b, &ALL, &inter);
            tabu_mis(&free_b, 33, 6000, &Ip, NULL);
        }

        /* Now run up to 6 rounds of EXACT 3-way alternating optimization! */
        int prev_M = -1;
        for (int rd = 0; rd < 6; rd++) {
            /* Update S2 (keep S0, S1, Ip fixed) */
            union_nmask(&S0, &N0); union_nmask(&S1, &N1);
            b_and(&bad, &N1, &Ip); union_nmask(&bad, &nbad);
            b_or(&sub, &N0, &nbad); b_andnot(&sub, &ALL, &sub);
            Bits nS2; int a2 = tabu_mis(&sub, b_pop(&S1), 3500, &nS2, &S2);
            if (a2 >= b_pop(&S2)) S2 = nS2;

            /* Update Ip (keep S0, S1, S2 fixed) */
            union_nmask(&S2, &N2); b_and(&inter, &N1, &N2); b_andnot(&free_b, &ALL, &inter);
            Bits nIp; int aip = tabu_mis(&free_b, 33, 8000, &nIp, &Ip);
            if (aip >= b_pop(&Ip)) Ip = nIp;

            /* Update S0 (keep S1, S2, Ip fixed) */
            b_or(&sub, &N1, &N2); b_andnot(&sub, &ALL, &sub);
            Bits nS0; int a0 = tabu_mis(&sub, 33, 3500, &nS0, &S0);
            if (a0 >= b_pop(&S0)) S0 = nS0;

            /* If S0+S1 < 33, try updating S1! */
            int s0_sz = b_pop(&S0), s1_sz = b_pop(&S1), s2_sz = b_pop(&S2), ip_sz = b_pop(&Ip);
            if (s0_sz + s1_sz < 33) {
                union_nmask(&S0, &N0);
                b_and(&bad, &N2, &Ip); union_nmask(&bad, &nbad);
                b_or(&sub, &N0, &nbad); b_andnot(&sub, &ALL, &sub);
                Bits nS1; int a1 = tabu_mis(&sub, 33 - s0_sz, 3500, &nS1, &S1);
                if (a1 >= s1_sz) S1 = nS1;
            }
            /* Re-evaluate exact M */
            int M = calc_M(&S0, &S1, &S2, &Ip);
            if (M == prev_M && rd >= 2) break;
            prev_M = M;

            /* Check if record! */
            if (M >= 12127 && verify_all(&S0, &S1, &S2, &Ip, &I33_ref)) {
                int diff_idx = (M - 12111) / 8;
                if (M >= 12111 && (M - 12111) % 8 == 0 && diff_idx >= 0 && diff_idx < 20) hist_M[diff_idx]++;
                if (M >= 12143) hits_ge_12143++;
                if (M >= 12144) hits_ge_12144++;
                if (M > best_M) {
                    best_M = M;
                    save_rec(save_path, M, &S0, &S1, &S2, &Ip, &I33_ref);
                    printf("  *** NEW BEST M=%d *** S0=%d S1=%d S2=%d Ip=%d (diff=%+d) tr=%d rd=%d t=%.2fs\n",
                           M, b_pop(&S0), b_pop(&S1), b_pop(&S2), b_pop(&Ip),
                           b_pop(&Ip) - b_pop(&S0), tr, rd, (double)(clock()-t0)/CLOCKS_PER_SEC);
                    fflush(stdout);
                }
            }
        }
        if ((tr + 1) % 250 == 0) {
            printf("  trial %d/%d | best_M=%d hits>=12143=%d hits>=12144=%d t=%.2fs\n",
                   tr+1, n_trials, best_M, hits_ge_12143, hits_ge_12144, (double)(clock()-t0)/CLOCKS_PER_SEC);
            fflush(stdout);
        }
    }
    printf("\nDONE in %.2fs | best_M=%d | hits>=12143=%d | hits>=12144=%d\n",
           (double)(clock()-t0)/CLOCKS_PER_SEC, best_M, hits_ge_12143, hits_ge_12144);
    printf("  hist (12111+8k): ");
    for (int i=2;i<20;i++) if (hist_M[i]) printf("%d:%d ", 12111+8*i, hist_M[i]);
    printf("\n");
    return 0;
}
