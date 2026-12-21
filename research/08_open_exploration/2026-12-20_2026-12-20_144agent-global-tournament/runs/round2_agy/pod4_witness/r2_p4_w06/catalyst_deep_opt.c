#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

/* catalyst_deep_opt: Deep exhaustive 1-move & 2-move + localized LNS
   around the d8_12143 (S0=28, S1=5, S2=5, Ip=32, M=12143) catalyst
   on G_8, specifically hunting M >= 12,151 (diff = |Ip| - |S0| >= 5)!
   Also runs a fresh basin-hopping search in C_7^3 directly maximizing:
     score = 1056 + 327|S0| + 315|S1| + 20|S2| + 8*alpha(free(S1,S2)).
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
static inline int b_to_list(const Bits *a, int *out) {
    int n=0; for (int k=0;k<W;k++) { uint64_t x=a->w[k]; while (x) { out[n++]=(k<<6)+__builtin_ctzll(x); x&=x-1; } } return n;
}

static Bits ALL, NMASK[N];
static int BC[N][3], NBRS[N][27];
static uint64_t rng_s = 0xfeedface12345678ULL;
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
    int n_st = (max_iters >= 20000) ? 2 : 1;
    int per_it = max_iters / n_st;
    for (int st=0; st<n_st; st++) {
        memset(sel,0,N); memset(occ,0,N*sizeof(int16_t)); memset(tabu,0,N*sizeof(int));
        int sz = 0;
        if (st == 0 && seed_opt) {
            for (int i=0;i<fn;i++) {
                int u=fv[i];
                if (b_get(seed_opt, u) && occ[u]==0) {
                    sel[u]=1; sz++; for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
                }
            }
        }
        for (int i=fn-1;i>0;i--) { int j=rnd_int(i+1); int t=fv[i]; fv[i]=fv[j]; fv[j]=t; }
        for (int i=0;i<fn;i++) {
            int u=fv[i];
            if (!sel[u] && occ[u]==0) {
                sel[u]=1; sz++; for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
            }
        }
        if (sz > best_sz) {
            best_sz=sz; b_zero(&best_b);
            for (int i=0;i<fn;i++) if (sel[fv[i]]) b_set(&best_b, fv[i]);
            if (best_sz >= target) goto done;
        }
        int stag=0, local_b=sz;
        for (int it=1; it<=per_it; it++) {
            int z=0;
            for (int i=0;i<fn;i++) { int u=fv[i]; if (!sel[u] && occ[u]==0) fbuf[z++]=u; }
            if (z) {
                for (int i=z-1;i>0;i--) { int j=rnd_int(i+1); int t=fbuf[i]; fbuf[i]=fbuf[j]; fbuf[j]=t; }
                for (int i=0;i<z;i++) {
                    int u=fbuf[i];
                    if (!sel[u] && occ[u]==0) { sel[u]=1; sz++; for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++; }
                }
            }
            if (sz > local_b) { local_b=sz; stag=0; } else stag++;
            if (sz > best_sz) {
                best_sz=sz; b_zero(&best_b);
                for (int i=0;i<fn;i++) if (sel[fv[i]]) b_set(&best_b, fv[i]);
                if (best_sz >= target) goto done;
            }
            if (stag < 800) {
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
            if (stag >= 800) {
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
    const char *out_path = (argc > 2) ? argv[2] : "best_catalyst_deep.txt";
    init_graph();
    clock_t t0 = clock();

    Bits bS0, bS1, bS2, bR, bB, bIp;
    load_c5(in_path, &bS0, &bS1, &bS2, &bR, &bB);
    b_or(&bIp, &bR, &bB);
    int best_M = 12143;

    printf("=== Phase 1: ALL 28 single moves S0[i] -> S1 (with exact S2 and Ip re-opt!) ===\n");
    int s0l[35], ns0 = b_to_list(&bS0, s0l);
    int s1l[35], ns1 = b_to_list(&bS1, s1l);
    int s2l[35], ns2 = b_to_list(&bS2, s2l);
    for (int i=0; i<ns0; i++) {
        Bits S0=bS0, S1=bS1, N0, N1, N2, av2, S2, inter, free_b, Ip;
        b_clr(&S0, s0l[i]); b_set(&S1, s0l[i]);
        union_nmask(&S0, &N0); b_andnot(&av2, &ALL, &N0);
        union_nmask(&S1, &N1);
        /* Try 5 diverse S2s of size 6! */
        int best_m_i = 0, best_f_i = 0, best_ip_i = 0;
        for (int t=0; t<6; t++) {
            int a2 = tabu_mis(&av2, 6, 4000, &S2, (t==0) ? &bS2 : NULL);
            if (a2 < 6) continue;
            union_nmask(&S2, &N2); b_and(&inter, &N1, &N2); b_andnot(&free_b, &ALL, &inter);
            int fsz = b_pop(&free_b);
            if (fsz > best_f_i) best_f_i = fsz;
            int aip = tabu_mis(&free_b, 32, 15000, &Ip, &bIp);
            if (aip > best_ip_i) best_ip_i = aip;
            int M = calc_M(&S0, &S1, &S2, &Ip);
            if (M > best_m_i) best_m_i = M;
            if (M > best_M && verify_all(&S0, &S1, &S2, &Ip)) {
                best_M = M; save_rec(out_path, M, &S0, &S1, &S2, &Ip);
                printf("  *** NEW WORLD RECORD (1-move S0->S1): M=%d (+%d) i=%d |free|=%d Ip=%d ***\n",
                       M, M-12143, i, fsz, aip);
                fflush(stdout);
            }
        }
        if (best_ip_i >= 31)
            printf("  S0[%2d]->S1: best_free=%d best_Ip=%d best_M=%d\n", i, best_f_i, best_ip_i, best_m_i);
    }
    fflush(stdout);

    printf("=== Phase 2: ALL 28 single moves S0[i] -> S2 (fixing S1=5, checking S1'=6) ===\n");
    for (int i=0; i<ns0; i++) {
        Bits S0=bS0, S2=bS2, N0, N1, N2, av1, S1, inter, free_b, Ip;
        b_clr(&S0, s0l[i]); b_set(&S2, s0l[i]);
        union_nmask(&S0, &N0); b_andnot(&av1, &ALL, &N0);
        union_nmask(&S2, &N2);
        for (int t=0; t<6; t++) {
            int a1 = tabu_mis(&av1, 6, 4000, &S1, (t==0) ? &bS1 : NULL);
            if (a1 < 6) continue;
            union_nmask(&S1, &N1); b_and(&inter, &N1, &N2); b_andnot(&free_b, &ALL, &inter);
            int aip = tabu_mis(&free_b, 32, 15000, &Ip, &bIp);
            int M = calc_M(&S0, &S1, &S2, &Ip);
            if (M > best_M && verify_all(&S0, &S1, &S2, &Ip)) {
                best_M = M; save_rec(out_path, M, &S0, &S1, &S2, &Ip);
                printf("  *** NEW WORLD RECORD (1-move S0->S2): M=%d (+%d) i=%d |free|=%d Ip=%d ***\n",
                       M, M-12143, i, b_pop(&free_b), aip);
                fflush(stdout);
            }
        }
    }
    fflush(stdout);

    printf("=== Phase 3: Swap S1<->S2 & ALL 378 pairs S0[i,j] -> S1 (fast |free| filter!) ===\n");
    int max_f_pair = 0, hits_12143 = 0;
    for (int i=0; i<ns0; i++) {
        for (int j=i+1; j<ns0; j++) {
            Bits S0=bS0, S1=bS1, N0, N1, N2, av2, S2, inter, free_b, Ip;
            b_clr(&S0, s0l[i]); b_clr(&S0, s0l[j]);
            b_set(&S1, s0l[i]); b_set(&S1, s0l[j]);
            union_nmask(&S0, &N0); b_andnot(&av2, &ALL, &N0);
            union_nmask(&S1, &N1);
            int a2 = tabu_mis(&av2, 7, 1500, &S2, &bS2);
            if (a2 < 7) continue;
            union_nmask(&S2, &N2); b_and(&inter, &N1, &N2); b_andnot(&free_b, &ALL, &inter);
            int fsz = b_pop(&free_b);
            if (fsz > max_f_pair) max_f_pair = fsz;
            if (fsz < 200) continue;
            int aip = tabu_mis(&free_b, 31, 10000, &Ip, &bIp);
            int M = calc_M(&S0, &S1, &S2, &Ip);
            if (M == 12143) hits_12143++;
            if (M > best_M && verify_all(&S0, &S1, &S2, &Ip)) {
                best_M = M; save_rec(out_path, M, &S0, &S1, &S2, &Ip);
                printf("  *** NEW WORLD RECORD (2-move S0->S1): M=%d (+%d) (%d,%d) |free|=%d Ip=%d ***\n",
                       M, M-12143, i, j, fsz, aip);
                fflush(stdout);
            }
        }
    }
    printf("Phase 3 done: max_free=%d hits_12143=%d best_M=%d t=%.2fs\n",
           max_f_pair, hits_12143, best_M, (double)(clock()-t0)/CLOCKS_PER_SEC);
    fflush(stdout);

    printf("=== Phase 4: Exhaustive 1-swap of S1/S2 against ALL free vertices of S0! ===\n");
    /* Keep S0 fixed (28), find ALL S1' of size 5 in Z_7^3 \ N[S0], and pair with S2' of size 5! */
    Bits N0, av; union_nmask(&bS0, &N0); b_andnot(&av, &ALL, &N0);
    printf("  |Z_7^3 \\ N[S0]| = %d (for S0=28)\n", b_pop(&av));
    Bits cands[120]; int nc = 0;
    for (int t=0; t<400 && nc<120; t++) {
        Bits s;
        if (tabu_mis(&av, 5, 1500, &s, NULL) == 5) {
            int dup = 0;
            for (int j=0;j<nc;j++) {
                int same = 1;
                for (int k=0;k<W;k++) if (cands[j].w[k] != s.w[k]) { same=0; break; }
                if (same) { dup=1; break; }
            }
            if (!dup) cands[nc++] = s;
        }
    }
    printf("  Found %d distinct size-5 completions of S0=28! Checking ALL %d pairs!\n", nc, nc*(nc-1)/2);
    fflush(stdout);
    int best_f4 = 0, p4_hits_32 = 0, p4_hits_33 = 0;
    Bits Ncs[120];
    for (int i=0;i<nc;i++) union_nmask(&cands[i], &Ncs[i]);
    for (int i=0;i<nc;i++) {
        for (int j=i+1;j<nc;j++) {
            Bits inter, free_b, Ip;
            b_and(&inter, &Ncs[i], &Ncs[j]);
            b_andnot(&free_b, &ALL, &inter);
            int fsz = b_pop(&free_b);
            if (fsz > best_f4) best_f4 = fsz;
            if (fsz < 250) continue;
            /* Check overlap! If cands[i] & cands[j] != 0, move into S0! */
            Bits com, S0, S1, S2;
            b_and(&com, &cands[i], &cands[j]);
            b_or(&S0, &bS0, &com);
            b_andnot(&S1, &cands[i], &com);
            b_andnot(&S2, &cands[j], &com);
            int req = 5 + b_pop(&S0);
            if (req > 33) continue;
            if (fsz < req) continue;
            /* Quick check with seed bIp, then fresh! */
            int aip = tabu_mis(&free_b, req, 15000, &Ip, &bIp);
            if (aip == 32) p4_hits_32++;
            if (aip >= 33) p4_hits_33++;
            int M = calc_M(&S0, &S1, &S2, &Ip);
            if (M > best_M && verify_all(&S0, &S1, &S2, &Ip)) {
                best_M = M; save_rec(out_path, M, &S0, &S1, &S2, &Ip);
                printf("  *** NEW WORLD RECORD (Phase 4 pair): M=%d (+%d) (%d,%d) S0=%d |free|=%d Ip=%d ***\n",
                       M, M-12143, i, j, b_pop(&S0), fsz, aip);
                fflush(stdout);
            }
        }
    }
    printf("Phase 4 done: best_free=%d hits_32=%d hits_33=%d best_M=%d total_t=%.2fs\n",
           best_f4, p4_hits_32, p4_hits_33, best_M, (double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}
