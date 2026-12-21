#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 343
#define W 6

typedef struct { uint64_t w[W]; } Bits;

static inline void b_zero(Bits *a) { memset(a->w, 0, sizeof(a->w)); }
static inline void b_set(Bits *a, int i) { a->w[i >> 6] |= 1ULL << (i & 63); }
static inline void b_clr(Bits *a, int i) { a->w[i >> 6] &= ~(1ULL << (i & 63)); }
static inline int b_get(const Bits *a, int i) { return (int)((a->w[i >> 6] >> (i & 63)) & 1ULL); }
static inline void b_or(Bits *dst, const Bits *a, const Bits *b) {
    for (int k = 0; k < W; k++) dst->w[k] = a->w[k] | b->w[k];
}
static inline void b_and(Bits *dst, const Bits *a, const Bits *b) {
    for (int k = 0; k < W; k++) dst->w[k] = a->w[k] & b->w[k];
}
static inline void b_andnot(Bits *dst, const Bits *a, const Bits *b) {
    for (int k = 0; k < W; k++) dst->w[k] = a->w[k] & ~b->w[k];
}
static inline void b_xor(Bits *dst, const Bits *a, const Bits *b) {
    for (int k = 0; k < W; k++) dst->w[k] = a->w[k] ^ b->w[k];
}
static inline int b_pop(const Bits *a) {
    int s = 0;
    for (int k = 0; k < W; k++) s += __builtin_popcountll(a->w[k]);
    return s;
}
static inline int b_empty(const Bits *a) {
    uint64_t x = 0;
    for (int k = 0; k < W; k++) x |= a->w[k];
    return x == 0;
}
static inline int b_eq(const Bits *a, const Bits *b) {
    for (int k = 0; k < W; k++) if (a->w[k] != b->w[k]) return 0;
    return 1;
}
static inline int b_hash(const Bits *a) {
    uint64_t h = 14695981039346656037ULL;
    for (int k = 0; k < W; k++) {
        h ^= a->w[k];
        h *= 1099511628211ULL;
    }
    return (int)(h & 0x7fffffff);
}
static inline uint64_t b_hash64(const Bits *a) {
    uint64_t h = 14695981039346656037ULL;
    for (int k = 0; k < W; k++) {
        h ^= a->w[k];
        h *= 1099511628211ULL;
    }
    return h;
}
static inline int b_to_list(const Bits *a, int *out) {
    int n = 0;
    for (int k = 0; k < W; k++) {
        uint64_t x = a->w[k];
        while (x) {
            int b = __builtin_ctzll(x);
            out[n++] = (k << 6) + b;
            x &= x - 1;
        }
    }
    return n;
}

static Bits ALL;
static Bits NMASK[N];
static int BC[N][3];
static int SHIFT_MAP[343][N];

static uint64_t rng_state = 0x123456789abcdef1ULL;
static inline uint64_t xrand(void) {
    uint64_t x = rng_state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_state = x;
    return x * 2685821657736338717ULL;
}
static inline int rint(int n) { return (int)(xrand() % (uint64_t)n); }

static void init_graph(void) {
    b_zero(&ALL);
    for (int i = 0; i < N; i++) {
        b_set(&ALL, i);
        BC[i][0] = i / 49;
        BC[i][1] = (i / 7) % 7;
        BC[i][2] = i % 7;
    }
    for (int i = 0; i < N; i++) {
        b_zero(&NMASK[i]);
        for (int j = 0; j < N; j++) {
            int ok = 1;
            for (int c = 0; c < 3; c++) {
                int d = abs(BC[i][c] - BC[j][c]);
                if (!(d <= 1 || d == 6)) { ok = 0; break; }
            }
            if (ok) b_set(&NMASK[i], j);
        }
    }
    for (int s = 0; s < 343; s++) {
        int dx = s / 49, dy = (s / 7) % 7, dz = s % 7;
        for (int i = 0; i < N; i++) {
            int nx = (BC[i][0] + dx) % 7;
            int ny = (BC[i][1] + dy) % 7;
            int nz = (BC[i][2] + dz) % 7;
            SHIFT_MAP[s][i] = nx * 49 + ny * 7 + nz;
        }
    }
}

static inline void union_nmask(const Bits *s, Bits *out) {
    b_zero(out);
    for (int k = 0; k < W; k++) {
        uint64_t x = s->w[k];
        while (x) {
            int b = __builtin_ctzll(x);
            int u = (k << 6) + b;
            for (int j = 0; j < W; j++) out->w[j] |= NMASK[u].w[j];
            x &= x - 1;
        }
    }
}

static inline void shift_bits(const Bits *s, int sid, Bits *out) {
    b_zero(out);
    const int *mp = SHIFT_MAP[sid];
    for (int k = 0; k < W; k++) {
        uint64_t x = s->w[k];
        while (x) {
            int b = __builtin_ctzll(x);
            b_set(out, mp[(k << 6) + b]);
            x &= x - 1;
        }
    }
}

static inline void aut_bits(const Bits *s, const int perm[3], const int sgn[3], const int sh[3], Bits *out) {
    b_zero(out);
    for (int k = 0; k < W; k++) {
        uint64_t x = s->w[k];
        while (x) {
            int b = __builtin_ctzll(x);
            int u = (k << 6) + b;
            int c0 = (sgn[0] * BC[u][perm[0]] + sh[0] + 70) % 7;
            int c1 = (sgn[1] * BC[u][perm[1]] + sh[1] + 70) % 7;
            int c2 = (sgn[2] * BC[u][perm[2]] + sh[2] + 70) % 7;
            b_set(out, c0 * 49 + c1 * 7 + c2);
            x &= x - 1;
        }
    }
}

/* Exact MIS on induced subgraph rem; returns best if > lb, else lb */
static int bb_best;
static Bits bb_best_set;
static int bb_nodes;
static int bb_limit;

static void dfs_mis(const Bits *rem, int cur_sz, const Bits *cur_set) {
    if (++bb_nodes > bb_limit) return;
    int rc = b_pop(rem);
    if (rc == 0) {
        if (cur_sz > bb_best) {
            bb_best = cur_sz;
            bb_best_set = *cur_set;
        }
        return;
    }
    if (cur_sz + rc <= bb_best) return;

    /* Find isolated or min-degree vertex in rem (degree includes self) */
    int best_v = -1, best_d = 999;
    Bits next_rem, next_set;
    for (int k = 0; k < W; k++) {
        uint64_t x = rem->w[k];
        while (x) {
            int b = __builtin_ctzll(x);
            int u = (k << 6) + b;
            int d = 0;
            for (int j = 0; j < W; j++) d += __builtin_popcountll(rem->w[j] & NMASK[u].w[j]);
            if (d == 1) {
                b_andnot(&next_rem, rem, &NMASK[u]);
                next_set = *cur_set;
                b_set(&next_set, u);
                dfs_mis(&next_rem, cur_sz + 1, &next_set);
                return;
            }
            if (d < best_d) {
                best_d = d;
                best_v = u;
                if (d == 2) goto found;
            }
            x &= x - 1;
        }
    }
found:
    if (best_d == 2) {
        /* Include best_v directly! (Degree 1 neighbor is strictly dominated) */
        b_andnot(&next_rem, rem, &NMASK[best_v]);
        next_set = *cur_set;
        b_set(&next_set, best_v);
        dfs_mis(&next_rem, cur_sz + 1, &next_set);
        return;
    }
    /* Upper bound via greedy coloring? Simple branch */
    b_andnot(&next_rem, rem, &NMASK[best_v]);
    next_set = *cur_set;
    b_set(&next_set, best_v);
    dfs_mis(&next_rem, cur_sz + 1, &next_set);

    next_rem = *rem;
    b_clr(&next_rem, best_v);
    dfs_mis(&next_rem, cur_sz, cur_set);
}

static int exact_alpha_free(const Bits *free_b, int lb, Bits *out_set, int *timed_out) {
    int cnt = b_pop(free_b);
    if (cnt <= lb) { *timed_out = 0; return lb; }
    bb_best = lb;
    b_zero(&bb_best_set);
    bb_nodes = 0;
    bb_limit = 500000;
    Bits empty;
    b_zero(&empty);
    dfs_mis(free_b, 0, &empty);
    *timed_out = (bb_nodes > bb_limit);
    if (out_set) *out_set = bb_best_set;
    return bb_best;
}

static int find_I33(Bits *out, int max_restarts, int max_iters) {
    int sel[35], order[N], fbuf[N];
    uint8_t occ[N];
    for (int r = 0; r < max_restarts; r++) {
        for (int i = 0; i < N; i++) order[i] = i;
        for (int i = N - 1; i > 0; i--) { int j = rint(i + 1); int t = order[i]; order[i] = order[j]; order[j] = t; }
        memset(occ, 0, N);
        int sz = 0;
        Bits free = ALL;
        for (int idx = 0; idx < N; idx++) {
            int u = order[idx];
            if (b_get(&free, u)) {
                sel[sz++] = u;
                b_andnot(&free, &free, &NMASK[u]);
                if (b_empty(&free)) break;
            }
        }
        if (sz == 33) goto ok;
        /* Update occ */
        for (int i = 0; i < sz; i++) {
            int u = sel[i];
            int nl[27], nc = b_to_list(&NMASK[u], nl);
            for (int j = 0; j < nc; j++) occ[nl[j]]++;
        }
        for (int it = 0; it < max_iters; it++) {
            int k_rem = (rint(4) == 0 && sz >= 2) ? 2 : 1;
            for (int m = 0; m < k_rem; m++) {
                int p = rint(sz);
                int u = sel[p];
                sel[p] = sel[--sz];
                int nl[27], nc = b_to_list(&NMASK[u], nl);
                for (int j = 0; j < nc; j++) occ[nl[j]]--;
            }
            int fn = 0;
            for (int u = 0; u < N; u++) if (occ[u] == 0) fbuf[fn++] = u;
            for (int i = fn - 1; i > 0; i--) { int j = rint(i + 1); int t = fbuf[i]; fbuf[i] = fbuf[j]; fbuf[j] = t; }
            for (int i = 0; i < fn; i++) {
                int v = fbuf[i];
                if (occ[v] == 0) {
                    sel[sz++] = v;
                    int nl[27], nc = b_to_list(&NMASK[v], nl);
                    for (int j = 0; j < nc; j++) occ[nl[j]]++;
                }
            }
            if (sz == 33) goto ok;
        }
    }
    return 0;
ok:
    b_zero(out);
    for (int i = 0; i < 33; i++) b_set(out, sel[i]);
    return 1;
}

static void save_witness_txt(const char *path, const Bits *S0, const Bits *S1, const Bits *S2, const Bits *Ip, const Bits *I33) {
    FILE *f = fopen(path, "w");
    if (!f) return;
    int lst[N], n;
    n = b_to_list(S0, lst);
    fprintf(f, "# S0 %d\n", n);
    for (int i = 0; i < n; i++) fprintf(f, "%d %d %d\n", BC[lst[i]][0], BC[lst[i]][1], BC[lst[i]][2]);
    n = b_to_list(S1, lst);
    fprintf(f, "# S1 %d\n", n);
    for (int i = 0; i < n; i++) fprintf(f, "%d %d %d\n", BC[lst[i]][0], BC[lst[i]][1], BC[lst[i]][2]);
    n = b_to_list(S2, lst);
    fprintf(f, "# S2 %d\n", n);
    for (int i = 0; i < n; i++) fprintf(f, "%d %d %d\n", BC[lst[i]][0], BC[lst[i]][1], BC[lst[i]][2]);
    n = b_to_list(Ip, lst);
    fprintf(f, "# Ip %d\n", n);
    for (int i = 0; i < n; i++) fprintf(f, "%d %d %d\n", BC[lst[i]][0], BC[lst[i]][1], BC[lst[i]][2]);
    n = b_to_list(I33, lst);
    fprintf(f, "# I33 %d\n", n);
    for (int i = 0; i < n; i++) fprintf(f, "%d %d %d\n", BC[lst[i]][0], BC[lst[i]][1], BC[lst[i]][2]);
    fclose(f);
}

#define MAX_SEEDS 600
static Bits SEEDS[MAX_SEEDS];
static uint64_t SEED_HASH[MAX_SEEDS];
static int N_SEEDS = 0;

/* Canonical orbit hash under all 48 signed perms * 343 shifts */
static const int PERMS[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
static int lex_cmp(const Bits *a, const Bits *b) {
    for (int k = 0; k < W; k++) {
        if (a->w[k] < b->w[k]) return -1;
        if (a->w[k] > b->w[k]) return 1;
    }
    return 0;
}

static void canonical_I33(const Bits *s, Bits *out) {
    int pts[33];
    int np = b_to_list(s, pts);
    Bits best = *s;
    int first = 1;
    for (int p = 0; p < 6; p++) {
        for (int sg = 0; sg < 8; sg++) {
            int sgn[3] = {(sg & 1) ? -1 : 1, (sg & 2) ? -1 : 1, (sg & 4) ? -1 : 1};
            int tc[33][3];
            for (int i = 0; i < np; i++) {
                for (int c = 0; c < 3; c++) {
                    tc[i][c] = (sgn[c] * BC[pts[i]][PERMS[p][c]] + 7) % 7;
                }
            }
            /* Translate each point to (0,0,0) and check? Just translate first 1..33 points! */
            for (int anchor = 0; anchor < np; anchor++) {
                Bits cand; b_zero(&cand);
                int ox = tc[anchor][0], oy = tc[anchor][1], oz = tc[anchor][2];
                for (int i = 0; i < np; i++) {
                    int x = (tc[i][0] - ox + 7) % 7;
                    int y = (tc[i][1] - oy + 7) % 7;
                    int z = (tc[i][2] - oz + 7) % 7;
                    b_set(&cand, x * 49 + y * 7 + z);
                }
                if (first || lex_cmp(&cand, &best) < 0) {
                    best = cand;
                    first = 0;
                }
            }
        }
    }
    *out = best;
}

int main(int argc, char **argv) {
    const char *save_path = (argc > 1) ? argv[1] : "best_p4tail.txt";
    init_graph();
    clock_t t0 = clock();

    /* Step 1: Collect distinct I_33 sets AND count isomorphism classes! */
    Bits canon_list[50];
    int n_canon = 0;
    for (int k = 0; k < 400; k++) {
        Bits s;
        if (!find_I33(&s, 20, 1200)) continue;
        uint64_t h = b_hash64(&s);
        int dup = 0;
        for (int j = 0; j < N_SEEDS; j++) {
            if (SEED_HASH[j] == h && b_eq(&SEEDS[j], &s)) { dup = 1; break; }
        }
        if (!dup && N_SEEDS < MAX_SEEDS) {
            SEEDS[N_SEEDS] = s;
            SEED_HASH[N_SEEDS] = h;
            N_SEEDS++;
            if (n_canon < 50 && N_SEEDS <= 150) {
                Bits cs;
                canonical_I33(&s, &cs);
                int cdup = 0;
                for (int c = 0; c < n_canon; c++) if (b_eq(&canon_list[c], &cs)) { cdup = 1; break; }
                if (!cdup) {
                    canon_list[n_canon++] = cs;
                    printf("  NEW I_33 ISO CLASS #%d (from seed %d)\n", n_canon, N_SEEDS - 1);
                    fflush(stdout);
                }
            }
        }
    }
    printf("Step 1: %d distinct I_33 sets, %d iso classes (in first 150) in %.2fs\n",
           N_SEEDS, n_canon, (double)(clock() - t0) / CLOCKS_PER_SEC);
    fflush(stdout);

    int best_M = 12111;
    int best_diff = 0;
    Bits best_S0, best_S1, best_S2, best_Ip, best_I33;
    b_zero(&best_S0); b_zero(&best_S1); b_zero(&best_S2); b_zero(&best_Ip); best_I33 = SEEDS[0];
    int gain_hist[20] = {0};

    /* Step 2: For EVERY iso class, ALL 342 nonzero shifts, AND ALL reachable S0 closures! */
    printf("=== Step 2: All %d iso classes x ALL 342 shifts (direct + reachable S0 closures) ===\n", n_canon);
    fflush(stdout);
    clock_t t2 = clock();
    int to_count = 0;
    for (int ci = 0; ci < n_canon; ci++) {
        Bits IA = canon_list[ci];
        int pts[33];
        b_to_list(&IA, pts);
        for (int sid = 1; sid < 343; sid++) {
            const int *mp = SHIFT_MAP[sid];
            int shifted[33];
            Bits IB; b_zero(&IB);
            for (int i = 0; i < 33; i++) {
                shifted[i] = mp[pts[i]];
                b_set(&IB, shifted[i]);
            }
            /* (a) Direct S0 = IA & IB */
            {
                Bits S0, S1, S2, N1, N2, inter, free_b, Ip;
                b_and(&S0, &IA, &IB);
                b_andnot(&S1, &IA, &S0);
                b_andnot(&S2, &IB, &S0);
                int s0_sz = b_pop(&S0);
                union_nmask(&S1, &N1);
                union_nmask(&S2, &N2);
                b_and(&inter, &N1, &N2);
                b_andnot(&free_b, &ALL, &inter);
                int f_sz = b_pop(&free_b);
                if (f_sz > s0_sz && f_sz >= s0_sz + best_diff) {
                    int to = 0;
                    int af = exact_alpha_free(&free_b, s0_sz + best_diff - 1, &Ip, &to);
                    if (to) to_count++;
                    int diff = af - s0_sz;
                    if (diff >= 1 && diff < 20) gain_hist[diff]++;
                    if (diff > best_diff) {
                        best_diff = diff;
                        best_M = 12111 + 8 * diff;
                        best_S0 = S0; best_S1 = S1; best_S2 = S2; best_Ip = Ip; best_I33 = IA;
                        save_witness_txt(save_path, &S0, &S1, &S2, &Ip, &IA);
                        printf("  NEW BEST [shift-direct]: M=%d (diff=%d) cls=%d d=(%d,%d,%d) |S0|=%d |free|=%d af=%d to=%d\n",
                               best_M, diff, ci, sid/49, (sid/7)%7, sid%7, s0_sz, f_sz, af, to);
                        fflush(stdout);
                    }
                }
            }
            /* (b) Reachable S0 closures for shifts with Lee-norm <= 2 (|dx|,|dy|,|dz| <= 2) */
            int dx = sid / 49, dy = (sid / 7) % 7, dz = sid % 7;
            if (dx > 3) dx -= 7;
            if (dy > 3) dy -= 7;
            if (dz > 3) dz -= 7;
            if (abs(dx) <= 1 && abs(dy) <= 1 && abs(dz) <= 1) {
                uint64_t reach[33];
                for (int v = 0; v < 33; v++) {
                    uint64_t m = 1ULL << v;
                    for (int u = 0; u < 33; u++) {
                        if (u != v && b_get(&NMASK[pts[v]], shifted[u])) m |= 1ULL << u;
                    }
                    reach[v] = m;
                }
                for (int k = 0; k < 33; k++) {
                    uint64_t bk = 1ULL << k, rk = reach[k];
                    for (int v = 0; v < 33; v++) if (reach[v] & bk) reach[v] |= rk;
                }
                uint64_t seen_c[64]; int n_sc = 0;
                for (int v = 0; v < 33; v++) {
                    uint64_t s0b = reach[v];
                    int s0_sz = __builtin_popcountll(s0b);
                    if (s0_sz < 1 || s0_sz > 18) continue;
                    int d = 0;
                    for (int j = 0; j < n_sc; j++) if (seen_c[j] == s0b) { d = 1; break; }
                    if (d) continue;
                    if (n_sc < 64) seen_c[n_sc++] = s0b;
                    Bits S0, S1, S2, N1, N2, inter, free_b, Ip;
                    b_zero(&S0); b_zero(&S1); b_zero(&S2);
                    for (int i = 0; i < 33; i++) {
                        if (s0b & (1ULL << i)) b_set(&S0, pts[i]);
                        else { b_set(&S1, pts[i]); b_set(&S2, shifted[i]); }
                    }
                    union_nmask(&S1, &N1);
                    union_nmask(&S2, &N2);
                    b_and(&inter, &N1, &N2);
                    b_andnot(&free_b, &ALL, &inter);
                    int f_sz = b_pop(&free_b);
                    if (f_sz >= s0_sz + (best_diff > 1 ? best_diff : 1)) {
                        int to = 0;
                        int af = exact_alpha_free(&free_b, s0_sz + (best_diff > 0 ? best_diff : 0), &Ip, &to);
                        if (to) to_count++;
                        int diff = af - s0_sz;
                        if (diff >= 1 && diff < 20) gain_hist[diff]++;
                        if (diff > best_diff) {
                            best_diff = diff;
                            best_M = 12111 + 8 * diff;
                            best_S0 = S0; best_S1 = S1; best_S2 = S2; best_Ip = Ip; best_I33 = IA;
                            save_witness_txt(save_path, &S0, &S1, &S2, &Ip, &IA);
                            printf("  NEW BEST [shift-reach]: M=%d (diff=%d) cls=%d d=(%d,%d,%d) |S0|=%d |free|=%d af=%d to=%d\n",
                                   best_M, diff, ci, dx, dy, dz, s0_sz, f_sz, af, to);
                            fflush(stdout);
                        }
                    }
                }
            }
        }
    }
    printf("Step 2 done in %.2fs | to=%d | best_M=%d (diff=%d)\n",
           (double)(clock() - t2) / CLOCKS_PER_SEC, to_count, best_M, best_diff);
    printf("  gain hist: ");
    for (int i = 1; i < 20; i++) if (gain_hist[i]) printf("%d:%d ", i, gain_hist[i]);
    printf("\n");
    fflush(stdout);

    /* Step 3: For EVERY iso class, ALL 48 signed perms x ALL 343 shifts! (16,464 automorphisms!) */
    printf("=== Step 3: All %d iso classes x ALL 16,464 automorphisms ===\n", n_canon);
    fflush(stdout);
    clock_t t3 = clock();
    int aut_hist[20] = {0};
    int aut_to = 0;
    for (int ci = 0; ci < n_canon; ci++) {
        Bits IA = canon_list[ci];
        int pts[33];
        b_to_list(&IA, pts);
        for (int p = 0; p < 6; p++) {
            for (int sg = 0; sg < 8; sg++) {
                int sgn[3] = {(sg & 1) ? -1 : 1, (sg & 2) ? -1 : 1, (sg & 4) ? -1 : 1};
                Bits IB0; b_zero(&IB0);
                for (int i = 0; i < 33; i++) {
                    int c0 = (sgn[0] * BC[pts[i]][PERMS[p][0]] + 7) % 7;
                    int c1 = (sgn[1] * BC[pts[i]][PERMS[p][1]] + 7) % 7;
                    int c2 = (sgn[2] * BC[pts[i]][PERMS[p][2]] + 7) % 7;
                    b_set(&IB0, c0 * 49 + c1 * 7 + c2);
                }
                for (int sid = 0; sid < 343; sid++) {
                    Bits IB;
                    shift_bits(&IB0, sid, &IB);
                    if (b_eq(&IA, &IB)) continue;
                    Bits S0, S1, S2, N1, N2, inter, free_b, Ip;
                    b_and(&S0, &IA, &IB);
                    int s0_sz = b_pop(&S0);
                    b_andnot(&S1, &IA, &S0);
                    b_andnot(&S2, &IB, &S0);
                    union_nmask(&S1, &N1);
                    union_nmask(&S2, &N2);
                    b_and(&inter, &N1, &N2);
                    b_andnot(&free_b, &ALL, &inter);
                    int f_sz = b_pop(&free_b);
                    if (f_sz >= s0_sz + (best_diff > 1 ? best_diff : 1)) {
                        int to = 0;
                        int af = exact_alpha_free(&free_b, s0_sz + (best_diff > 0 ? best_diff : 0), &Ip, &to);
                        if (to) aut_to++;
                        int diff = af - s0_sz;
                        if (diff >= 1 && diff < 20) aut_hist[diff]++;
                        if (diff > best_diff) {
                            best_diff = diff;
                            best_M = 12111 + 8 * diff;
                            best_S0 = S0; best_S1 = S1; best_S2 = S2; best_Ip = Ip; best_I33 = IA;
                            save_witness_txt(save_path, &S0, &S1, &S2, &Ip, &IA);
                            printf("  NEW BEST [aut]: M=%d (diff=%d) cls=%d p=%d sg=%d sid=%d |S0|=%d |free|=%d af=%d to=%d\n",
                                   best_M, diff, ci, p, sg, sid, s0_sz, f_sz, af, to);
                            fflush(stdout);
                        }
                    }
                }
            }
        }
    }
    printf("Step 3 done in %.2fs | to=%d | best_M=%d (diff=%d)\n",
           (double)(clock() - t3) / CLOCKS_PER_SEC, aut_to, best_M, best_diff);
    printf("  aut hist: ");
    for (int i = 1; i < 20; i++) if (aut_hist[i]) printf("%d:%d ", i, aut_hist[i]);
    printf("\n");
    fflush(stdout);

    /* Step 4: Check ALL pairs (SEEDS[i], SEEDS[j]) for ALL N_SEEDS! */
    printf("=== Step 4: All pairs among %d distinct I_33 sets (%d pairs) ===\n",
           N_SEEDS, N_SEEDS * (N_SEEDS - 1) / 2);
    fflush(stdout);
    clock_t t4 = clock();
    int p_hist[20] = {0};
    int p_to = 0, max_f_m_s0 = -999;
    int mf_s0 = 0, mf_f = 0;
    for (int i = 0; i < N_SEEDS; i++) {
        Bits IA = SEEDS[i];
        for (int j = i + 1; j < N_SEEDS; j++) {
            Bits IB = SEEDS[j];
            Bits S0, S1, S2, N1, N2, inter, free_b, Ip;
            b_and(&S0, &IA, &IB);
            int s0_sz = b_pop(&S0);
            b_andnot(&S1, &IA, &S0);
            b_andnot(&S2, &IB, &S0);
            union_nmask(&S1, &N1);
            union_nmask(&S2, &N2);
            b_and(&inter, &N1, &N2);
            b_andnot(&free_b, &ALL, &inter);
            int f_sz = b_pop(&free_b);
            if (f_sz - s0_sz > max_f_m_s0) {
                max_f_m_s0 = f_sz - s0_sz;
                mf_s0 = s0_sz; mf_f = f_sz;
            }
            if (f_sz >= s0_sz + (best_diff > 1 ? best_diff : 1)) {
                int to = 0;
                int af = exact_alpha_free(&free_b, s0_sz + (best_diff > 0 ? best_diff : 0), &Ip, &to);
                if (to) p_to++;
                int diff = af - s0_sz;
                if (diff >= 1 && diff < 20) p_hist[diff]++;
                if (diff > best_diff) {
                    best_diff = diff;
                    best_M = 12111 + 8 * diff;
                    best_S0 = S0; best_S1 = S1; best_S2 = S2; best_Ip = Ip; best_I33 = IA;
                    save_witness_txt(save_path, &S0, &S1, &S2, &Ip, &IA);
                    printf("  NEW BEST [pair]: M=%d (diff=%d) (i,j)=(%d,%d) |S0|=%d |free|=%d af=%d to=%d\n",
                           best_M, diff, i, j, s0_sz, f_sz, af, to);
                    fflush(stdout);
                }
            }
        }
    }
    printf("Step 4 done in %.2fs | max(f-s0)=%d (s0=%d, f=%d) | to=%d | best_M=%d (diff=%d)\n",
           (double)(clock() - t4) / CLOCKS_PER_SEC, max_f_m_s0, mf_s0, mf_f, p_to, best_M, best_diff);
    printf("  pair hist: ");
    for (int i = 1; i < 20; i++) if (p_hist[i]) printf("%d:%d ", i, p_hist[i]);
    printf("\n");
    fflush(stdout);

    /* Step 5: Direct pairs of DIFFERENT iso classes x random shifts (200k pairs!) */
    printf("=== Step 5: Random cross-class & same-class pairs (|S0| small) ===\n");
    fflush(stdout);
    clock_t t5 = clock();
    int r_to = 0;
    for (int trial = 0; trial < 200000; trial++) {
        int i = rint(N_SEEDS);
        int j = rint(N_SEEDS);
        int sid = rint(343);
        Bits IA = SEEDS[i], IB;
        shift_bits(&SEEDS[j], sid, &IB);
        if (b_eq(&IA, &IB)) continue;
        Bits S0, S1, S2, N1, N2, inter, free_b, Ip;
        b_and(&S0, &IA, &IB);
        int s0_sz = b_pop(&S0);
        if (s0_sz == 33) continue;
        b_andnot(&S1, &IA, &S0);
        b_andnot(&S2, &IB, &S0);
        union_nmask(&S1, &N1);
        union_nmask(&S2, &N2);
        b_and(&inter, &N1, &N2);
        b_andnot(&free_b, &ALL, &inter);
        int f_sz = b_pop(&free_b);
        if (f_sz >= s0_sz + best_diff + 1) {
            int to = 0;
            int af = exact_alpha_free(&free_b, s0_sz + best_diff, &Ip, &to);
            if (to) r_to++;
            int diff = af - s0_sz;
            if (diff > best_diff) {
                best_diff = diff;
                best_M = 12111 + 8 * diff;
                best_S0 = S0; best_S1 = S1; best_S2 = S2; best_Ip = Ip; best_I33 = IA;
                save_witness_txt(save_path, &S0, &S1, &S2, &Ip, &IA);
                printf("  NEW BEST [rand-pair]: M=%d (diff=%d) trial=%d (i,j,sid)=(%d,%d,%d) |S0|=%d |free|=%d af=%d to=%d\n",
                       best_M, diff, trial, i, j, sid, s0_sz, f_sz, af, to);
                fflush(stdout);
            }
        }
    }
    printf("Step 5 done in %.2fs | to=%d | FINAL BEST M=%d (diff=%d)\n",
           (double)(clock() - t5) / CLOCKS_PER_SEC, r_to, best_M, best_diff);
    return 0;
}
