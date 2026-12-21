/* Exact exhaustive d=4 lattice packing search on the 7/2 torus.
 *
 * Enumerates all sublattices B of Z^4 of index M in row HNF
 *   B = [[a,b,c,e],[0,d,f,g],[0,0,h,i],[0,0,0,j]]
 * with a*d*h*j = M, 0<=b<d, 0<=c,f<h, 0<=e,g,i<j.
 * R = adj(B) Z^4 mod M has order M; packing iff for all nonzero r in R
 *   max_k min(r_k, M-r_k) * 7 >= 2*M.
 * All arithmetic integer (int64). No floating point.
 *
 * Usage: d4_lattice M [maxcount] [quiet]
 *   maxcount=0 -> exhaustive, else stop after that many packings found.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef long long ll;
typedef unsigned long long ull;
static ll M, T2;
static ll B[4][4];

static inline int good4(const int r[4]) {
    int mx = 0;
    for (int i = 0; i < 4; i++) {
        int x = r[i];
        int c = x <= M - x ? x : (int)(M - x);
        if (c > mx) mx = c;
    }
    if (mx == 0) return 1; /* zero vector is not tested as conflict */
    return 7LL * mx >= T2;
}

/* open-addressing set of encoded residues, capacity 512 */
#define HCAP 512
static ull hkeys[HCAP];
static inline ull encode(const int r[4]) {
    return (ull)r[0] + (ull)M * ((ull)r[1] + (ull)M * ((ull)r[2] + (ull)M * (ull)r[3]));
}
static inline int hinsert(ull key) {
    ull h = (key * 11400714819323198485ULL) >> 55; /* 9 bits */
    for (;;) {
        if (hkeys[h] == key) return 0;
        if (hkeys[h] == ~0ULL) { hkeys[h] = key; return 1; }
        h = (h + 1) & (HCAP - 1);
    }
}

static int adjcols[4][4]; /* columns of adj(B) mod M */
static int compute_adjcols(void) {
    /* X = adj(B) = M * B^{-1}, integer upper triangular. Solve B x = M e_j. */
    ll X[4][4];
    for (int j = 0; j < 4; j++) {
        ll x[4] = {0,0,0,0};
        for (int i = 3; i >= 0; i--) {
            ll val = (i == j) ? M : 0;
            for (int k = i + 1; k < 4; k++) val -= B[i][k] * x[k];
            if (B[i][i] == 0 || val % B[i][i] != 0) return 0;
            x[i] = val / B[i][i];
        }
        for (int i = 0; i < 4; i++) X[i][j] = x[i];
    }
    for (int j = 0; j < 4; j++) {
        /* skip zero columns; collapse columns whose gcd is M */
        ll g = M;
        for (int i = 0; i < 4; i++) {
            ll v = X[i][j] % M; if (v < 0) v += M;
            adjcols[j][i] = (int)v;
            ll w = v;
            while (w) { ll t = g % w; g = w; w = t; }
        }
        if (g == M) { adjcols[j][0]=adjcols[j][1]=adjcols[j][2]=adjcols[j][3]=0; }
    }
    return 1;
}

/* Try to generate R and check packing. Returns 1 iff packing. */
static int check_current(void) {
    if (!compute_adjcols()) return -1;
    memset(hkeys, 0xFF, sizeof(hkeys));
    int S[160][4];
    int nS = 1;
    S[0][0]=S[0][1]=S[0][2]=S[0][3]=0;
    hinsert(encode(S[0]));
    for (int g = 0; g < 4; g++) {
        int col[4] = {adjcols[g][0],adjcols[g][1],adjcols[g][2],adjcols[g][3]};
        if (!col[0]&&!col[1]&&!col[2]&&!col[3]) continue;
        ll gg = M;
        for (int i = 0; i < 4; i++) {
            ll w = col[i];
            while (w) { ll t = gg % w; gg = w; w = t; }
        }
        ll order = M / gg;
        if (order == 1) continue;
        /* Generate cosets of <col> over existing S. */
        int base[160][4];
        int nb = nS;
        memcpy(base, S, sizeof(int)*4*nb);
        int added = 0;
        for (int si = 0; si < nb; si++) {
            int cur[4] = {base[si][0],base[si][1],base[si][2],base[si][3]};
            for (ll k = 1; k < order; k++) {
                for (int i = 0; i < 4; i++) {
                    cur[i] += col[i];
                    if (cur[i] >= M) cur[i] -= (int)M;
                }
                if (!good4(cur)) return 0;
                ull key = encode(cur);
                if (hinsert(key)) {
                    if (nS >= 160) return 0;
                    for (int i=0;i<4;i++) S[nS][i]=cur[i];
                    nS++;
                    added++;
                }
            }
        }
        if (nb > 1 && added == 0) continue;
    }
    if (nS != M) {
        fprintf(stderr, "WARN nS=%d != M=%lld\n", nS, M);
        return 0;
    }
    return 1;
}

static ll examined = 0, ninternal = 0;
static int maxcount = 0;
static int found = 0;
static FILE *outf = NULL;

static void report(ll a,ll b,ll c,ll e,ll d,ll f,ll g,ll h,ll i,ll j) {
    found++;
    if (outf) {
        fprintf(outf, "{\"a\":%lld,\"b\":%lld,\"c\":%lld,\"e\":%lld,\"d\":%lld,\"f\":%lld,\"g\":%lld,\"h\":%lld,\"i\":%lld,\"j\":%lld}\n",
                a,b,c,e,d,f,g,h,i,j);
    }
    if (found <= 5)
        printf("WIN a=%lld b=%lld c=%lld e=%lld d=%lld f=%lld g=%lld h=%lld i=%lld j=%lld\n",
               a,b,c,e,d,f,g,h,i,j);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s M [maxcount] [outfile|-]\n", argv[0]); return 2; }
    M = atoll(argv[1]); T2 = 2*M;
    if (argc > 2) maxcount = atoi(argv[2]);
    if (argc > 3 && strcmp(argv[3], "-") != 0) outf = fopen(argv[3], "w");

    for (ll a = 1; a <= M; a++) if (M % a == 0) {
      ll r1 = M / a;
      for (ll d = 1; d <= r1; d++) if (r1 % d == 0) {
        ll r2 = r1 / d;
        for (ll h = 1; h <= r2; h++) if (r2 % h == 0) {
          ll j = r2 / h;
          for (ll b = 0; b < d; b++)
          for (ll c = 0; c < h; c++)
          for (ll f = 0; f < h; f++)
          for (ll e = 0; e < j; e++)
          for (ll g = 0; g < j; g++)
          for (ll i = 0; i < j; i++) {
            examined++;
            B[0][0]=a; B[0][1]=b; B[0][2]=c; B[0][3]=e;
            B[1][0]=0; B[1][1]=d; B[1][2]=f; B[1][3]=g;
            B[2][0]=0; B[2][1]=0; B[2][2]=h; B[2][3]=i;
            B[3][0]=0; B[3][1]=0; B[3][2]=0; B[3][3]=j;
            int r = check_current();
            if (r < 0) { fprintf(stderr, "adj failed\n"); return 3; }
            if (r) {
                report(a,b,c,e,d,f,g,h,i,j);
                if (maxcount && found >= maxcount) goto done;
            }
          }
        }
      }
    }
done:
    printf("RESULT M=%lld examined=%lld found=%d\n", M, examined, found);
    if (outf) fclose(outf);
    return 0;
}
