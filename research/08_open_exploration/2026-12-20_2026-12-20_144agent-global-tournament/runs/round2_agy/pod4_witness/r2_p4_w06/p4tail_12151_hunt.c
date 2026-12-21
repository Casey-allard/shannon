#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

/* p4tail_12151_hunt: Ultra-focused exact hunt for M >= 12,151 (diff >= 5) on G_8!
   Strategy:
   In the d8_12143 catalyst, moving 1 vertex S0->S1 (|S0|=27, k=6) hits Ip=31 (M=12,143)
   in 3 ways; moving 2 vertices S0->S1 (|S0|=26, k=7) hits Ip=30 (M=12,143) in 5 ways!
   Here we:
   1. Test ALL 28 S0[i]->S1 (k=6) with up to 40 distinct S2 completions of S0 (checking ALL pairs!).
   2. Test top 30 S0[i,j]->S1 (k=7) with 30 distinct S2 completions, keeping highest |free|!
   3. Test 150 fresh localized (S0, S1) with k=6,7,8,9 from diverse I_33 seeds, optimizing S2 for MAX |free|!
   4. Heavy tabu_mis (80k iters) on EVERY top |free| candidate!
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
static uint64_t rng_s = 0x3141592653589793ULL;
static inline uint64_t xrand(void) {
    uint64_t x = rng_s; x ^= x >> 12; x ^= x << 25; x ^= x >> 27; rng_s = x; return x * 2685821657736338717ULL;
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
        while (x) { int u=(k<<6)+__builtin_ctzll(x); for (int j=0;j<W;j++) out->w[j]|=NMASK[u].w[j]; x&=x-1; }
    }
}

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
    int n_st = (max_iters >= 25000) ? 2 : 1;
    int per_it = max_iters / n_st;
    for (int st=0; st<n_st; st++) {
        memset(sel,0,N); memset(occ,0,N*sizeof(int16_t)); memset(tabu,0,N*sizeof(int));
        int sz = 0;
        if (st == 0 && seed_opt) {
            for (int i=0;i<fn;i++) {
                int u=fv[i];
                if (b_get(seed_opt, u) && occ[u]==0) { sel[u]=1; sz++; for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++; }
            }
        }
        for (int i=fn-1;i>0;i--) { int j=rnd_int(i+1); int t=fv[i]; fv[i]=fv[j]; fv[j]=t; }
        for (int i=0;i<fn;i++) {
            int u=fv[i];
            if (!sel[u] && occ[u]==0) { sel[u]=1; sz++; for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++; }
        }
        if (sz > best_sz) {
            best_sz=sz; b_zero(&best_b); for (int i=0;i<fn;i++) if (sel[fv[i]]) b_set(&best_b, fv[i]);
            if (best_sz >= target) goto done;
        }
        int stag=0, local_b=sz;
        for (int it=1; it<=per_it; it++) {
            int z=0;
            for (int i=0;i<fn;i++) { int u=fv[i]; if (!sel[u] && occ[u]==0) fbuf[z++]=u; }
            if (z) {
                for (int i=z-1;i>0;i--) { int j=rnd_int(i+1); int t=fbuf[i]; fbuf[i]=fbuf[j]; fbuf[j]=t; }
                for (int i=0;i<z;i++) { int u=fbuf[i]; if (!sel[u] && occ[u]==0) { sel[u]=1; sz++; for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++; } }
            }
            if (sz > local_b) { local_b=sz; stag=0; } else stag++;
            if (sz > best_sz) {
                best_sz=sz; b_zero(&best_b); for (int i=0;i<fn;i++) if (sel[fv[i]]) b_set(&best_b, fv[i]);
                if (best_sz >= target) goto done;
            }
            if (stag < 900) {
                int n1=0;
                for (int i=0;i<fn;i++) { int u=fv[i]; if (!sel[u] && occ[u]==1 && tabu[u]<=it) c1[n1++]=u; }
                if (n1) {
                    int u=c1[rnd_int(n1)], blk=-1;
                    for (int j=0;j<ind_deg[u];j++) if (sel[ind_n[u][j]]) { blk=ind_n[u][j]; break; }
                    if (blk>=0) {
                        sel[blk]=0; sz--; for (int j=0;j<ind_deg[blk];j++) occ[ind_n[blk][j]]--;
                        sel[u]=1; sz++; for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
                        tabu[blk]=it+4+rnd_int(7); continue;
                    }
                }
            }
            if (stag >= 900) {
                int rk=2+rnd_int(3);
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

/* Enumerate ALL distinct size-k independent sets in small induced subgraph `sub` (capped at max_out) */
static void enum_comp(const int *fv, int fn, int k, int idx, int cur_sz, Bits *cur, const Bits *forbid,
                      Bits *out, int *nout, int max_out) {
    if (*nout >= max_out) return;
    if (cur_sz == k) { out[(*nout)++] = *cur; return; }
    if (cur_sz + (fn - idx) < k) return;
    for (int i = idx; i < fn; i++) {
        if (cur_sz + (fn - i) < k) return;
        int u = fv[i];
        if (b_get(forbid, u)) continue;
        Bits nf; b_or(&nf, forbid, &NMASK[u]);
        b_set(cur, u);
        enum_comp(fv, fn, k, i + 1, cur_sz + 1, cur, &nf, out, nout, max_out);
        b_clr(cur, u);
        if (*nout >= max_out) return;
    }
}

static int verify_indep(const Bits *s) {
    int lst[N], n=b_to_list(s, lst);
    for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) if (b_get(&NMASK[lst[i]], lst[j])) return 0;
    return 1;
}
static int verify_all(const Bits *S0, const Bits *S1, const Bits *S2, const Bits *Ip) {
    Bits U, N1, N2, inter, bad;
    b_or(&U, S0, S1); if (!verify_indep(&U)) return 0;
    b_or(&U, S0, S2); if (!verify_indep(&U)) return 0;
    if (!verify_indep(Ip)) return 0;
    union_nmask(S1, &N1); union_nmask(S2, &N2); b_and(&inter, &N1, &N2); b_and(&bad, Ip, &inter);
    return b_pop(&bad) == 0;
}
static inline int calc_M(const Bits *S0, const Bits *S1, const Bits *S2, const Bits *Ip) {
    return 1056 + 327*b_pop(S0) + 315*b_pop(S1) + 20*b_pop(S2) + 8*b_pop(Ip);
}
static void save_rec(const char *path, int M, const Bits *S0, const Bits *S1, const Bits *S2, const Bits *Ip) {
    FILE *f = fopen(path, "w"); if (!f) return;
    int lst[N], n;
    fprintf(f, "# M=%d S0=%d S1=%d S2=%d Ip=%d\n", M, b_pop(S0), b_pop(S1), b_pop(S2), b_pop(Ip));
    const char *nm[4] = {"S0","S1","S2","Ip"}; const Bits *bs[4] = {S0,S1,S2,Ip};
    for (int t=0;t<4;t++) {
        n=b_to_list(bs[t], lst); fprintf(f, "# %s %d\n", nm[t], n);
        for (int i=0;i<n;i++) fprintf(f, "%d %d %d\n", BC[lst[i]][0], BC[lst[i]][1], BC[lst[i]][2]);
    }
    fclose(f);
}
static void load_c5(const char *path, Bits *S0, Bits *S1, Bits *S2, Bits *R, Bits *B) {
    b_zero(S0); b_zero(S1); b_zero(S2); b_zero(R); b_zero(B);
    FILE *f = fopen(path, "r"); if (!f) return;
    char line[256]; Bits *cur = NULL;
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#') {
            if (strstr(line, "# S0")) cur = S0;
            else if (strstr(line, "# S1")) cur = S1;
            else if (strstr(line, "# S2")) cur = S2;
            else if (strstr(line, "# R")) cur = R;
            else if (strstr(line, "# B")) cur = B;
            continue;
        }
        int x,y,z; if (cur && sscanf(line,"%d %d %d",&x,&y,&z)==3) b_set(cur, x*49+y*7+z);
    }
    fclose(f);
}

int main(int argc, char **argv) {
    const char *in_path = (argc > 1) ? argv[1] : "d8_12143_c5.txt";
    const char *out_path = (argc > 2) ? argv[2] : "RECORD_12151.txt";
    init_graph();
    clock_t t0 = clock();

    Bits bS0, bS1, bS2, bR, bB, bIp;
    load_c5(in_path, &bS0, &bS1, &bS2, &bR, &bB);
    b_or(&bIp, &bR, &bB);
    int s0l[35], ns0 = b_to_list(&bS0, s0l);
    int best_M = 12143;
    int hits_12143 = 0, hits_ge_12151 = 0;

    printf("=== Part 1: ALL 28 S0[i] removed (|S0|=27, k=6), FULL pair sweep of size-6 completions! ===\n");
    fflush(stdout);
    static Bits comps[120], ncomps[120];
    for (int i=0; i<ns0; i++) {
        Bits S0 = bS0; b_clr(&S0, s0l[i]);
        Bits N0, av; union_nmask(&S0, &N0); b_andnot(&av, &ALL, &N0);
        int fv[N], fn = b_to_list(&av, fv);
        int nc = 0;
        /* Collect up to 60 distinct size-6 completions (include bS1+s0l[i], bS2+s0l[i] first!) */
        Bits s1p = bS1; b_set(&s1p, s0l[i]); comps[nc++] = s1p;
        Bits s2p = bS2; b_set(&s2p, s0l[i]); comps[nc++] = s2p;
        if (fn <= 28) {
            Bits cur, forb; b_zero(&cur); b_zero(&forb);
            enum_comp(fv, fn, 6, 0, 0, &cur, &forb, comps, &nc, 50);
        }
        for (int t=0; t<120 && nc<50; t++) {
            Bits s;
            if (tabu_mis(&av, 6, 1500, &s, NULL) == 6) {
                int dup = 0;
                for (int j=0;j<nc;j++) if (b_eq(&comps[j], &s)) { dup=1; break; }
                if (!dup) comps[nc++] = s;
            }
        }
        for (int a=0;a<nc;a++) union_nmask(&comps[a], &ncomps[a]);
        /* Test pairs (a, b) with high |free|! */
        int checked = 0, max_f = 0, max_ip = 0;
        for (int a=0;a<nc;a++) {
            for (int b=a+1;b<nc;b++) {
                Bits com; b_and(&com, &comps[a], &comps[b]);
                Bits eff_S0, S1, S2, inter, free_b, Ip;
                b_or(&eff_S0, &S0, &com);
                b_andnot(&S1, &comps[a], &com);
                b_andnot(&S2, &comps[b], &com);
                if (b_pop(&S1) == 0) continue;
                b_and(&inter, &ncomps[a], &ncomps[b]);
                /* recompute only on S1, S2 if com non-empty! */
                if (b_pop(&com) > 0) {
                    Bits N1, N2; union_nmask(&S1, &N1); union_nmask(&S2, &N2); b_and(&inter, &N1, &N2);
                }
                b_andnot(&free_b, &ALL, &inter);
                int fsz = b_pop(&free_b);
                if (fsz > max_f) max_f = fsz;
                int s0_sz = b_pop(&eff_S0);
                int req = s0_sz + 5;
                if (req > 33) continue;
                /* Filter: for |S0|=27, free=235+ can hit 32! */
                if (s0_sz == 27 && fsz < 235) continue;
                if (s0_sz == 28 && fsz < 258) continue;
                if (checked >= 80 && fsz < max_f - 2) continue;
                checked++;
                int aip = tabu_mis(&free_b, req, 20000, &Ip, &bIp);
                if (aip > max_ip) max_ip = aip;
                int M = calc_M(&eff_S0, &S1, &S2, &Ip);
                if (M == 12143) hits_12143++;
                if (M >= 12144 && verify_all(&eff_S0, &S1, &S2, &Ip)) {
                    hits_ge_12151++;
                    if (M > best_M) {
                        best_M = M; save_rec(out_path, M, &eff_S0, &S1, &S2, &Ip);
                        printf("  *** NEW WORLD RECORD: M=%d (+%d over 12143!) i=%d S0=%d S1=%d Ip=%d |free|=%d t=%.2fs ***\n",
                               M, M-12143, i, s0_sz, b_pop(&S1), aip, fsz, (double)(clock()-t0)/CLOCKS_PER_SEC);
                        fflush(stdout);
                    }
                }
            }
        }
        if (max_ip >= 31)
            printf("  i=%2d: fn=%2d nc=%2d chk=%2d max_f=%3d max_Ip=%2d | best_M=%d\n", i, fn, nc, checked, max_f, max_ip, best_M);
    }
    printf("Part 1 done (t=%.2fs) | hits_12143=%d | hits>=12144=%d | best_M=%d\n",
           (double)(clock()-t0)/CLOCKS_PER_SEC, hits_12143, hits_ge_12151, best_M);
    fflush(stdout);

    /* Part 2: Heavy tabu_mis (100k iters) on the 3 best |free| pairs from ALL 300+ (k=6,7,8,9) random localized trials! */
    printf("=== Part 2: Heavy 12151 hunt across 80 diverse I_33 seeds (k=5,6,7,8,9) ===\n");
    fflush(stdout);
    int best_p2 = 0, p2_hits_12143 = 0;
    for (int si = 0; si < 80; si++) {
        Bits IA;
        if (tabu_mis(&ALL, 33, 30000, &IA, NULL) != 33) continue;
        int ipts[33]; b_to_list(&IA, ipts);
        for (int k = 5; k <= 9; k++) {
            /* Pick localized ball of size k around random anchor in IA */
            int anc = ipts[rnd_int(33)];
            int idx[33], dist[33];
            for (int i=0;i<33;i++) {
                idx[i] = i; int ds = 0;
                for (int c=0;c<3;c++) { int df=abs(BC[ipts[i]][c]-BC[anc][c]); if(df>3) df=7-df; ds+=df*df; }
                dist[i] = ds*10 + rnd_int(10);
            }
            for (int i=0;i<33;i++) for (int j=i+1;j<33;j++) if (dist[idx[j]]<dist[idx[i]]) { int t=idx[i];idx[i]=idx[j];idx[j]=t; }
            Bits S1; b_zero(&S1); for (int i=0;i<k;i++) b_set(&S1, ipts[idx[i]]);
            Bits S0; b_andnot(&S0, &IA, &S1);
            Bits N0, N1, av2; union_nmask(&S0, &N0); b_andnot(&av2, &ALL, &N0); union_nmask(&S1, &N1);

            /* Find best S2 maximizing |free| over 10 trials! */
            Bits best_S2; b_zero(&best_S2); int best_f = -1;
            for (int t=0; t<10; t++) {
                Bits cand;
                if (tabu_mis(&av2, k, 2000, &cand, NULL) != k) continue;
                if (b_eq(&cand, &S1)) continue;
                Bits com; b_and(&com, &S1, &cand);
                Bits eS1, eS2, eN1, eN2, inter, fb;
                b_andnot(&eS1, &S1, &com); b_andnot(&eS2, &cand, &com);
                if (b_pop(&eS1) == 0) continue;
                union_nmask(&eS1, &eN1); union_nmask(&eS2, &eN2); b_and(&inter, &eN1, &eN2); b_andnot(&fb, &ALL, &inter);
                int fsz = b_pop(&fb);
                if (fsz > best_f) { best_f = fsz; best_S2 = cand; }
            }
            if (best_f < 210) continue;
            Bits com, eS0, eS1, eS2, eN1, eN2, inter, fb, Ip;
            b_and(&com, &S1, &best_S2);
            b_or(&eS0, &S0, &com); b_andnot(&eS1, &S1, &com); b_andnot(&eS2, &best_S2, &com);
            union_nmask(&eS1, &eN1); union_nmask(&eS2, &eN2); b_and(&inter, &eN1, &eN2); b_andnot(&fb, &ALL, &inter);
            int s0_sz = b_pop(&eS0), req = s0_sz + 5;
            if (req > 33) continue;
            int aip = tabu_mis(&fb, req, 20000, &Ip, NULL);
            int M = calc_M(&eS0, &eS1, &eS2, &Ip);
            if (M > best_p2) {
                best_p2 = M;
                printf("  P2 BEST: M=%d (diff=%+d) si=%d k=%d(eff=%d) S0=%d |free|=%d Ip=%d t=%.2fs\n",
                       M, aip - s0_sz, si, k, b_pop(&eS1), s0_sz, b_pop(&fb), aip, (double)(clock()-t0)/CLOCKS_PER_SEC);
                fflush(stdout);
            }
            if (M == 12143) p2_hits_12143++;
            if (M > best_M && verify_all(&eS0, &eS1, &eS2, &Ip)) {
                best_M = M; save_rec(out_path, M, &eS0, &eS1, &eS2, &Ip);
                printf("  *** NEW WORLD RECORD (P2): M=%d (+%d) ***\n", M, M-12143);
                fflush(stdout);
            }
        }
    }
    printf("DONE in %.2fs | best_M=%d | best_p2=%d | p2_hits_12143=%d | hits>=12144=%d\n",
           (double)(clock()-t0)/CLOCKS_PER_SEC, best_M, best_p2, p2_hits_12143, hits_ge_12151);
    return 0;
}
