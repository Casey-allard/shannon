/* Phase 94 w1: exact full hitting scan for a rank-10 10x30 matrix over F7.
   Enumerates all 7^10 coefficient vectors c != 0 and checks whether some
   column j has (c^T K)_j in {3,4} mod 7.  Uses split lookup tables (halves
   of 5 coefficient digits) for speed; pthreads over the high half. */
#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>
#include <stdint.h>

static int K[10][30];
static int LO[30][16807];
static int HI[30][16807];
static long bad_counts[64];
static int NTHREADS;

static void *worker(void *arg) {
    long tid = (long)arg;
    long bad = 0;
    for (long ch = tid; ch < 16807; ch += NTHREADS) {
        for (long cl = 0; cl < 16807; cl++) {
            if (ch == 0 && cl == 0) continue;
            int hit = 0;
            for (int j = 0; j < 30; j++) {
                int v = LO[j][cl] + HI[j][ch];
                v = v % 7;
                if (v == 3 || v == 4) { hit = 1; break; }
            }
            if (!hit) bad++;
        }
    }
    bad_counts[tid] = bad;
    return NULL;
}

int main(int argc, char **argv) {
    const char *path = argc > 1 ? argv[1] : "work/Knew.txt";
    FILE *f = fopen(path, "r");
    if (!f) { perror("open"); return 1; }
    for (int i = 0; i < 10; i++)
        for (int j = 0; j < 30; j++) {
            if (fscanf(f, "%d", &K[i][j]) != 1) { fprintf(stderr, "bad input\n"); return 1; }
        }
    fclose(f);
    NTHREADS = argc > 2 ? atoi(argv[2]) : 8;
    if (NTHREADS > 64) NTHREADS = 64;
    for (int j = 0; j < 30; j++) {
        for (int code = 0; code < 16807; code++) {
            int t = code, s = 0;
            for (int i = 0; i < 5; i++) { s += (t % 7) * K[i][j]; t /= 7; }
            LO[j][code] = s % 7;
            t = code; s = 0;
            for (int i = 0; i < 5; i++) { s += (t % 7) * K[i + 5][j]; t /= 7; }
            HI[j][code] = s % 7;
        }
    }
    pthread_t th[64];
    for (long t = 0; t < NTHREADS; t++) pthread_create(&th[t], NULL, worker, (void *)t);
    long bad = 0;
    for (int t = 0; t < NTHREADS; t++) { pthread_join(th[t], NULL); bad += bad_counts[t]; }
    long long total = 282475249LL - 1;
    printf("total_nonzero=%lld bad_nonzero=%ld\n", total, bad);
    return bad == 0 ? 0 : 2;
}
