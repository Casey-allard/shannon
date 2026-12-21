#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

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
static int BC[N][3];
static int NBRS[N][27];

static uint64_t rng_s = 0x517cc1b727220a95ULL;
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

/* Fast tabu 1->1 plateau MIS solver on induced subgraph `free_b`! */
static int tabu_mis(const Bits *free_b, int target, int max_iters, Bits *out_set) {
    int fv[N], fn = b_to_list(free_b, fv);
    if (fn == 0) { if (out_set) b_zero(out_set); return 0; }
    /* Precompute induced neighbors */
    uint8_t in_f[N]; memset(in_f, 0, N);
    for (int i=0;i<fn;i++) in_f[fv[i]] = 1;
    int ind_n[N][27], ind_deg[N];
    for (int i=0;i<fn;i++) {
        int u = fv[i], d = 0;
        for (int j=0;j<27;j++) {
            int v = NBRS[u][j];
            if (v != u && in_f[v]) ind_n[u][d++] = v;
        }
        ind_deg[u] = d;
    }

    uint8_t sel[N]; int16_t occ[N]; int tabu[N];
    int best_sz = 0;
    Bits best_b; b_zero(&best_b);
    int c1[N], fbuf[N], c2[N];

    /* Do 2 fast starts if budget allows */
    int n_st = (max_iters >= 40000) ? 3 : 1;
    int per_it = max_iters / n_st;

    for (int st = 0; st < n_st; st++) {
        memset(sel, 0, N); memset(occ, 0, N * sizeof(int16_t)); memset(tabu, 0, N * sizeof(int));
        int sz = 0;
        /* Shuffle fv */
        for (int i=fn-1;i>0;i--) { int j=rnd_int(i+1); int t=fv[i]; fv[i]=fv[j]; fv[j]=t; }
        for (int i=0;i<fn;i++) {
            int u = fv[i];
            if (occ[u] == 0) {
                sel[u] = 1; sz++;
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
            /* Greedy fill occ==0 */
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
            if (sz > local_b) { local_b = sz; stag = 0; } else stag++;
            if (sz > best_sz) {
                best_sz = sz; b_zero(&best_b);
                for (int i=0;i<fn;i++) if (sel[fv[i]]) b_set(&best_b, fv[i]);
                if (best_sz >= target) goto done;
            }
            /* Plateau swap occ==1 */
            if (stag < 1500) {
                int n1 = 0;
                for (int i=0;i<fn;i++) { int u=fv[i]; if (!sel[u] && occ[u]==1 && tabu[u]<=it) c1[n1++]=u; }
                if (n1) {
                    int u = c1[rnd_int(n1)];
                    int blk = -1;
                    for (int j=0;j<ind_deg[u];j++) if (sel[ind_n[u][j]]) { blk=ind_n[u][j]; break; }
                    if (blk >= 0) {
                        sel[blk]=0; sz--;
                        for (int j=0;j<ind_deg[blk];j++) occ[ind_n[blk][j]]--;
                        sel[u]=1; sz++;
                        for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
                        tabu[blk] = it + 4 + rnd_int(8);
                        continue;
                    }
                }
            }
            /* Kick occ==2 or random */
            if (stag >= 1500) {
                int rk = 2 + rnd_int(3);
                for (int m=0;m<rk && sz>0;m++) {
                    int p = rnd_int(sz);
                    for (int i=0;i<fn;i++) if (sel[fv[i]] && p-- == 0) {
                        int v=fv[i]; sel[v]=0; sz--;
                        for (int j=0;j<ind_deg[v];j++) occ[ind_n[v][j]]--;
                        tabu[v] = it + 6;
                        break;
                    }
                }
                stag = 0;
                continue;
            }
            int n2 = 0;
            for (int i=0;i<fn;i++) { int u=fv[i]; if (!sel[u] && occ[u]==2 && tabu[u]<=it) c2[n2++]=u; }
            if (n2) {
                int u = c2[rnd_int(n2)];
                for (int j=0;j<ind_deg[u];j++) {
                    int v = ind_n[u][j];
                    if (sel[v]) {
                        sel[v]=0; sz--;
                        for (int k=0;k<ind_deg[v];k++) occ[ind_n[v][k]]--;
                        tabu[v] = it + 5 + rnd_int(6);
                    }
                }
                sel[u]=1; sz++;
                for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
            } else {
                int u = fv[rnd_int(fn)];
                if (!sel[u]) {
                    for (int j=0;j<ind_deg[u];j++) {
                        int v = ind_n[u][j];
                        if (sel[v]) {
                            sel[v]=0; sz--;
                            for (int k=0;k<ind_deg[v];k++) occ[ind_n[v][k]]--;
                            tabu[v] = it + 6;
                        }
                    }
                    sel[u]=1; sz++;
                    for (int j=0;j<ind_deg[u];j++) occ[ind_n[u][j]]++;
                }
            }
        }
    }
done:
    if (out_set) *out_set = best_b;
    return best_sz;
}

static int verify_bits_indep(const Bits *s) {
    int lst[N], n = b_to_list(s, lst);
    for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) if (b_get(&NMASK[lst[i]], lst[j])) return 0;
    return 1;
}

static int verify_triple(const Bits *S0, const Bits *S1, const Bits *S2, const Bits *Ip, const Bits *I33) {
    Bits U;
    b_or(&U, S0, S1); if (!verify_bits_indep(&U)) return 0;
    b_or(&U, S0, S2); if (!verify_bits_indep(&U)) return 0;
    if (!verify_bits_indep(Ip)) return 0;
    if (!verify_bits_indep(I33)) return 0;
    Bits N1, N2, inter;
    union_nmask(S1, &N1); union_nmask(S2, &N2); b_and(&inter, &N1, &N2);
    Bits bad; b_and(&bad, Ip, &inter);
    if (b_pop(&bad) != 0) return 0;
    return 1;
}

static void save_record(const char *path, int M, const Bits *S0, const Bits *S1, const Bits *S2, const Bits *Ip, const Bits *I33) {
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

static void load_c5_file(const char *path, Bits *S0, Bits *S1, Bits *S2, Bits *R, Bits *B) {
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
        int x, y, z;
        if (cur && sscanf(line, "%d %d %d", &x, &y, &z) == 3) b_set(cur, x*49 + y*7 + z);
    }
    fclose(f);
}

static int find_I33_fast(Bits *out) {
    for (int att=0;att<4;att++) {
        if (tabu_mis(&ALL, 33, 25000, out) == 33) return 1;
    }
    return 0;
}

/* Compute exact score M = 1056 + 327|S0| + 315|S1| + 20|S2| + 8|Ip| */
static inline int calc_M(const Bits *S0, const Bits *S1, const Bits *S2, const Bits *Ip) {
    return 1056 + 327*b_pop(S0) + 315*b_pop(S1) + 20*b_pop(S2) + 8*b_pop(Ip);
}

int main(int argc, char **argv) {
    const char *c5_path = (argc > 1) ? argv[1] : "d8_12143_c5.txt";
    const char *save_path = (argc > 2) ? argv[2] : "best_p4tail_killer.txt";
    init_graph();
    clock_t t0 = clock();

    Bits S0, S1, S2, R, B, N1, N2, inter, free_b, Ip;
    load_c5_file(c5_path, &S0, &S1, &S2, &R, &B);
    printf("=== Step 1: Check d8_12143's own (S0,S1,S2) free set! ===\n");
    printf("Loaded S0=%d S1=%d S2=%d R=%d B=%d\n", b_pop(&S0), b_pop(&S1), b_pop(&S2), b_pop(&R), b_pop(&B));
    union_nmask(&S1, &N1); union_nmask(&S2, &N2); b_and(&inter, &N1, &N2); b_andnot(&free_b, &ALL, &inter);
    int af = tabu_mis(&free_b, 33, 400000, &Ip);
    printf("  |free|=%d tabu_alpha(free)=%d -> M=%d (t=%.2fs)\n",
           b_pop(&free_b), af, calc_M(&S0,&S1,&S2,&Ip), (double)(clock()-t0)/CLOCKS_PER_SEC);
    fflush(stdout);

    int best_M = 12111;
    Bits I33_ref; b_or(&I33_ref, &S0, &S1);
    if (calc_M(&S0,&S1,&S2,&Ip) > best_M && verify_triple(&S0,&S1,&S2,&Ip,&I33_ref)) {
        best_M = calc_M(&S0,&S1,&S2,&Ip);
        save_record(save_path, best_M, &S0, &S1, &S2, &Ip, &I33_ref);
    }

    /* Step 2: Check dropping 1..2 vertices from S2 of d8_12143! */
    printf("=== Step 2: Dropping 1..2 vertices from S2 of d8_12143 (cost -20/-40 vs +8*dIp) ===\n");
    int s2_lst[35], s2_n = b_to_list(&S2, s2_lst);
    for (int i=0;i<s2_n;i++) {
        Bits S2p = S2; b_clr(&S2p, s2_lst[i]);
        union_nmask(&S2p, &N2); b_and(&inter, &N1, &N2); b_andnot(&free_b, &ALL, &inter);
        int a2 = tabu_mis(&free_b, 33, 80000, &Ip);
        int M2 = calc_M(&S0, &S1, &S2p, &Ip);
        printf("  drop S2[%d]: |free|=%d af=%d M=%d\n", i, b_pop(&free_b), a2, M2);
    }
    fflush(stdout);

    /* Step 3: Perturb d8_12143! Move 1..4 vertices of S0 -> S1 (and fill S2 from Z_7^3 \ N[S0])! */
    printf("=== Step 3: Perturb d8_12143 (|S0| in 20..28, |S1|=|S2|=33-|S0|, ALSO allow S2 != shift) ===\n");
    int best_by_k[34] = {0};
    int hits_12144 = 0;
    Bits base_S0 = S0, base_S1 = S1, base_S2 = S2;
    int s0_lst[35], s0_n = b_to_list(&base_S0, s0_lst);
    for (int trial = 0; trial < 400; trial++) {
        /* Remove 1..6 random points from S0 (move into S1 candidate pool or allow full re-opt of S1,S2) */
        int k_add = 1 + rnd_int(6);
        Bits cur_S0 = base_S0, cur_S1 = base_S1;
        for (int m=0;m<k_add;m++) {
            int p = rnd_int(s0_n);
            int u = s0_lst[p];
            if (b_get(&cur_S0, u)) { b_clr(&cur_S0, u); b_set(&cur_S1, u); }
        }
        /* All of Z_7^3 \ N[cur_S0] can hold S2! */
        Bits N0, avail2, cur_S2, cur_Ip;
        union_nmask(&cur_S0, &N0);
        b_andnot(&avail2, &ALL, &N0);
        int k_tgt = b_pop(&cur_S1);
        int a_s2 = tabu_mis(&avail2, k_tgt, 6000, &cur_S2);
        if (a_s2 < k_tgt - 1) continue;
        union_nmask(&cur_S1, &N1); union_nmask(&cur_S2, &N2);
        b_and(&inter, &N1, &N2); b_andnot(&free_b, &ALL, &inter);
        int req = (best_M - 1056 - 327*b_pop(&cur_S0) - 315*b_pop(&cur_S1) - 20*b_pop(&cur_S2) + 7) / 8;
        if (req < 0) req = 0;
        if (req > 33) continue;
        if (b_pop(&free_b) < req) continue;
        int a_ip = tabu_mis(&free_b, req > 33 ? 33 : req, 20000, &cur_Ip);
        int M = calc_M(&cur_S0, &cur_S1, &cur_S2, &cur_Ip);
        int k = b_pop(&cur_S1);
        if (k < 34 && M > best_by_k[k]) best_by_k[k] = M;
        if (M >= 12144) {
            if (verify_triple(&cur_S0, &cur_S1, &cur_S2, &cur_Ip, &I33_ref)) {
                hits_12144++;
                if (M > best_M) {
                    best_M = M;
                    save_record(save_path, M, &cur_S0, &cur_S1, &cur_S2, &cur_Ip, &I33_ref);
                    printf("  *** NEW RECORD (perturb): M=%d S0=%d S1=%d S2=%d Ip=%d |free|=%d trial=%d ***\n",
                           M, b_pop(&cur_S0), b_pop(&cur_S1), b_pop(&cur_S2), b_pop(&cur_Ip), b_pop(&free_b), trial);
                    fflush(stdout);
                }
            }
        }
    }
    printf("Step 3 done (t=%.2fs) | hits>=12144=%d | best_M=%d\n", (double)(clock()-t0)/CLOCKS_PER_SEC, hits_12144, best_M);
    fflush(stdout);

    /* Step 4: COMPLETELY FROM SCRATCH! Generate 20 diverse I_33 sets, test ALL k in {4,5,6,7,8,9,10,12,15}
       with localized balls S1 around EVERY anchor vertex of I_33, PLUS random S1 subsets!
       And optimize S2 in Z_7^3 \ N[S0] specifically to MINIMIZE |N[S1] & N[S2]| (i.e. MAXIMIZE |free|)! */
    printf("=== Step 4: From-scratch localized S1/S2 sweep across 25 diverse I_33 seeds ===\n");
    fflush(stdout);
    int best_scratch_M = 0;
    int best_diff_by_k[34]; for (int i=0;i<34;i++) best_diff_by_k[i] = -999;

    for (int si = 0; si < 25; si++) {
        Bits IA;
        if (!find_I33_fast(&IA)) continue;
        int ipts[33]; b_to_list(&IA, ipts);

        /* For each k in {4,5,6,7,8,9,10,12,14}, try 3 localized balls + 2 random subsets */
        const int ks[] = {4, 5, 6, 7, 8, 9, 10, 12, 14};
        for (int ki = 0; ki < 9; ki++) {
            int k = ks[ki];
            for (int mode = 0; mode < 8; mode++) {
                /* Build S1 of size k inside IA */
                int chosen[33];
                if (mode < 5) {
                    /* Nearest k vertices in Lee distance to a random anchor in IA */
                    int anchor = ipts[rnd_int(33)];
                    int dist[33], idx[33];
                    for (int i=0;i<33;i++) {
                        idx[i] = i;
                        int dsum = 0, u = ipts[i];
                        for (int c=0;c<3;c++) {
                            int df = abs(BC[u][c] - BC[anchor][c]);
                            if (df > 3) df = 7 - df;
                            dsum += df * df;
                        }
                        dist[i] = dsum;
                    }
                    /* Simple sort */
                    for (int i=0;i<33;i++) for (int j=i+1;j<33;j++) if (dist[idx[j]] < dist[idx[i]]) {
                        int t=idx[i]; idx[i]=idx[j]; idx[j]=t;
                    }
                    for (int i=0;i<k;i++) chosen[i] = idx[i];
                } else if (mode < 7) {
                    /* Slab: closest k to a random axis value! */
                    int ax = rnd_int(3), val = rnd_int(7);
                    int dist[33], idx[33];
                    for (int i=0;i<33;i++) {
                        idx[i] = i;
                        int df = abs(BC[ipts[i]][ax] - val); if (df > 3) df = 7 - df;
                        dist[i] = df * 10 + rnd_int(10);
                    }
                    for (int i=0;i<33;i++) for (int j=i+1;j<33;j++) if (dist[idx[j]] < dist[idx[i]]) {
                        int t=idx[i]; idx[i]=idx[j]; idx[j]=t;
                    }
                    for (int i=0;i<k;i++) chosen[i] = idx[i];
                } else {
                    /* Random k vertices */
                    int idx[33]; for (int i=0;i<33;i++) idx[i]=i;
                    for (int i=32;i>0;i--) { int j=rnd_int(i+1); int t=idx[i]; idx[i]=idx[j]; idx[j]=t; }
                    for (int i=0;i<k;i++) chosen[i] = idx[i];
                }
                Bits cur_S1; b_zero(&cur_S1);
                for (int i=0;i<k;i++) b_set(&cur_S1, ipts[chosen[i]]);
                Bits cur_S0; b_andnot(&cur_S0, &IA, &cur_S1);

                Bits N0, avail2;
                union_nmask(&cur_S0, &N0);
                b_andnot(&avail2, &ALL, &N0);
                union_nmask(&cur_S1, &N1);

                /* Find S2 in avail2 of size k (try 3 diverse S2s, pick the one maximizing |free|!) */
                Bits best_S2; b_zero(&best_S2); int best_fsz = -1;
                for (int s2t = 0; s2t < 4; s2t++) {
                    Bits cand_S2;
                    int as2 = tabu_mis(&avail2, k, 2000, &cand_S2);
                    if (as2 < k) continue;
                    if (b_eq(&cand_S2, &cur_S1)) continue;
                    /* Also allow dropping common elements S1 & S2 into S0! */
                    union_nmask(&cand_S2, &N2);
                    b_and(&inter, &N1, &N2);
                    b_andnot(&free_b, &ALL, &inter);
                    int fsz = b_pop(&free_b);
                    if (fsz > best_fsz) { best_fsz = fsz; best_S2 = cand_S2; }
                }
                if (best_fsz < 0) continue;
                /* Move S1 & S2 into S0? */
                Bits com; b_and(&com, &cur_S1, &best_S2);
                if (b_pop(&com) > 0) {
                    b_or(&cur_S0, &cur_S0, &com);
                    b_andnot(&cur_S1, &cur_S1, &com);
                    b_andnot(&best_S2, &best_S2, &com);
                }
                int s0_sz = b_pop(&cur_S0);
                int s1_sz = b_pop(&cur_S1);
                if (s1_sz == 0) continue;
                union_nmask(&cur_S1, &N1); union_nmask(&best_S2, &N2);
                b_and(&inter, &N1, &N2); b_andnot(&free_b, &ALL, &inter);
                int target_ip = s0_sz + 5;
                if (target_ip > 33) target_ip = 33;
                Bits cur_Ip;
                int a_ip = tabu_mis(&free_b, target_ip, 15000, &cur_Ip);
                int diff = a_ip - s0_sz;
                int M = calc_M(&cur_S0, &cur_S1, &best_S2, &cur_Ip);
                if (s1_sz < 34 && diff > best_diff_by_k[s1_sz]) best_diff_by_k[s1_sz] = diff;
                if (M > best_scratch_M) {
                    if (verify_triple(&cur_S0, &cur_S1, &best_S2, &cur_Ip, &IA)) {
                        best_scratch_M = M;
                        printf("  SCRATCH BEST: M=%d (diff=%d) si=%d k=%d(eff=%d) mode=%d S0=%d free=%d Ip=%d t=%.2fs\n",
                               M, diff, si, k, s1_sz, mode, s0_sz, b_pop(&free_b), a_ip,
                               (double)(clock()-t0)/CLOCKS_PER_SEC);
                        fflush(stdout);
                    }
                }
                if (M > best_M && verify_triple(&cur_S0, &cur_S1, &best_S2, &cur_Ip, &IA)) {
                    best_M = M;
                    save_record(save_path, M, &cur_S0, &cur_S1, &best_S2, &cur_Ip, &IA);
                    printf("  *** NEW GLOBAL RECORD (scratch): M=%d (diff=%d) ***\n", M, diff);
                    fflush(stdout);
                }
            }
        }
        if ((si + 1) % 5 == 0) {
            printf("  seed %d/25 done | best_scratch_M=%d best_M=%d t=%.2fs\n",
                   si+1, best_scratch_M, best_M, (double)(clock()-t0)/CLOCKS_PER_SEC);
            fflush(stdout);
        }
    }
    printf("\n=== Best scratch diff by effective |S1| ===\n");
    for (int k=1;k<34;k++) if (best_diff_by_k[k] > -999) {
        printf("  |S1|=%2d |S0|=%2d: max_diff=%+d (M=%d)\n", k, 33-k, best_diff_by_k[k], 12111+8*best_diff_by_k[k]);
    }
    printf("FINAL: best_M=%d best_scratch_M=%d total_t=%.2fs\n", best_M, best_scratch_M, (double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}
