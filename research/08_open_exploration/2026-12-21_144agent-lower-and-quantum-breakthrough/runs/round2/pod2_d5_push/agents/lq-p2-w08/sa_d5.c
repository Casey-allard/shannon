/* Simulated annealing for independent set of size M in C7^5 (Z_7^5).
 *
 * Fixed-size swap chain: maintain M selected vertices, energy E = number of
 * conflicting pairs (pairs whose difference lies in {-1,0,1}^5 \ {0}).
 * Move: pick v in S, u not in S, propose swap; Metropolis acceptance at T.
 * Also supports variable-size grand-canonical toggles if mode=gc.
 *
 * Build: clang -O3 -march=native -o sa_d5 sa_d5.c
 * Usage: ./sa_d5 M steps cycles T0 T1 seed initfile(out or "-") K candidates outprefix logfile
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 16807
#define DEG 242
#define D 5

static int neigh[N][DEG];
static unsigned char coord[N][D];
static unsigned char sel[N];
static short nconf[N];

static uint64_t rngstate;
static inline uint64_t xrand(void) {
    uint64_t x = rngstate;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rngstate = x;
    return x * 2685821657736338717ULL;
}
static inline double urand(void) { return (xrand() >> 11) * (1.0 / 9007199254740992.0); }

static void build(void) {
    for (int v = 0; v < N; v++) {
        int x = v;
        for (int j = 0; j < D; j++) { coord[v][j] = x % 7; x /= 7; }
    }
    int oi = 0;
    for (int a0 = -1; a0 <= 1; a0++) for (int a1 = -1; a1 <= 1; a1++)
    for (int a2 = -1; a2 <= 1; a2++) for (int a3 = -1; a3 <= 1; a3++)
    for (int a4 = -1; a4 <= 1; a4++) {
        if (!a0 && !a1 && !a2 && !a3 && !a4) continue;
        int off[D] = {a0, a1, a2, a3, a4};
        for (int v = 0; v < N; v++) {
            int id = 0, p = 1;
            for (int j = 0; j < D; j++) {
                int c = (int)coord[v][j] + off[j];
                if (c < 0) c += 7; else if (c > 6) c -= 7;
                id += c * p; p *= 7;
            }
            neigh[v][oi] = id;
        }
        oi++;
    }
}

static inline int adjacent(int u, int v) {
    for (int j = 0; j < D; j++) {
        int d = (int)coord[u][j] - (int)coord[v][j];
        if (d < 0) d = -d;
        if (d > 1 && d < 6) return 0;
    }
    return 1;
}

static void clear_state(void) {
    memset(sel, 0, sizeof(sel));
    memset(nconf, 0, sizeof(nconf));
}

/* returns energy of current selection and fills Slist */
static long compute_state(int *Slist, int *Mout) {
    int m = 0;
    for (int v = 0; v < N; v++) if (sel[v]) Slist[m++] = v;
    memset(nconf, 0, sizeof(nconf));
    for (int i = 0; i < m; i++) {
        int v = Slist[i];
        for (int k = 0; k < DEG; k++) nconf[neigh[v][k]]++;
    }
    long E = 0;
    for (int i = 0; i < m; i++) E += nconf[Slist[i]];
    *Mout = m;
    return E / 2;
}

static int load_seed(const char *path, int *Slist, int *Mout) {
    FILE *f = fopen(path, "r");
    if (!f) return -1;
    clear_state();
    char line[256];
    while (fgets(line, sizeof(line), f)) {
        int c[D];
        if (sscanf(line, "%d %d %d %d %d", &c[0], &c[1], &c[2], &c[3], &c[4]) != 5) continue;
        int id = c[0] + 7*c[1] + 49*c[2] + 343*c[3] + 2401*c[4];
        sel[id] = 1;
    }
    fclose(f);
    return compute_state(Slist, Mout);
}

/* fill selection to exactly M with random unselected vertices */
static void fill_random(int *Slist, int *Mout, int M) {
    int m = *Mout;
    while (m < M) {
        int u = (int)(xrand() % N);
        if (!sel[u]) { sel[u] = 1; Slist[m++] = u; }
    }
    *Mout = m;
}

static void recompute_from_sel(int *Slist, int *Mout, long *E) {
    *E = compute_state(Slist, Mout);
}

static void save_set(const char *path, int *Slist, int m) {
    char tmp[1024];
    snprintf(tmp, sizeof(tmp), "%s.tmp", path);
    FILE *f = fopen(tmp, "w");
    if (!f) return;
    for (int i = 0; i < m; i++) {
        int v = Slist[i];
        int x = v;
        int c[D];
        for (int j = 0; j < D; j++) { c[j] = x % 7; x /= 7; }
        fprintf(f, "%d %d %d %d %d\n", c[0], c[1], c[2], c[3], c[4]);
    }
    fclose(f);
    rename(tmp, path);
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "usage: %s M steps cycles T0 T1 seed initfile K outprefix logfile\n", argv[0]);
        return 1;
    }
    int M = atoi(argv[1]);
    long steps = atol(argv[2]);      /* total moves across all cycles */
    int cycles = atoi(argv[3]);
    double T0 = atof(argv[4]);
    double T1 = atof(argv[5]);
    rngstate = (uint64_t)atoll(argv[6]) * 6364136223846793005ULL + 1442695040888963407ULL;
    if (rngstate == 0) rngstate = 88172645463325252ULL;
    const char *initfile = argv[7];
    int K = atoi(argv[8]);
    const char *outprefix = argv[9];
    const char *logfile = argv[10];
    (void)argc;
    build();
    int Slist[2048]; int m;
    clear_state();
    if (strcmp(initfile, "-") != 0) {
        if (load_seed(initfile, Slist, &m) < 0) { fprintf(stderr, "cannot load %s\n", initfile); return 1; }
    } else {
        m = 0;
    }
    if (m < M) fill_random(Slist, &m, M);
    if (m > M) { fprintf(stderr, "seed has %d > M=%d\n", m, M); return 1; }
    long E; recompute_from_sel(Slist, &m, &E);
    long bestE = E; int bestSlist[2048];
    memcpy(bestSlist, Slist, sizeof(int)*m);
    FILE *log = fopen(logfile, "w");
    if (!log) log = stderr;
    fprintf(log, "# M=%d steps=%ld cycles=%d T0=%g T1=%g K=%d init=%s seed=%s E_start=%ld\n",
            M, steps, cycles, T0, T1, K, initfile, argv[6], E);
    fflush(log);
    if (E == 0) {
        char sp[512]; snprintf(sp, sizeof(sp), "%s_M%d_E0.txt", outprefix, m);
        save_set(sp, Slist, m);
        fprintf(log, "FOUND_E0_START M=%d file=%s\n", m, sp);
        fclose(log); return 0;
    }
    long per_cycle = steps / (cycles > 0 ? cycles : 1);
    long global_it = 0;
    double beta_start = 1.0 / T0, beta_end = 1.0 / T1;
    for (int cy = 0; cy < cycles; cy++) {
        /* geometric temperature ladder within cycle: T = T0 * (T1/T0)^(t/per_cycle) */
        double ratio = T1 / T0;
        for (long it = 0; it < per_cycle; it++, global_it++) {
            double frac = (double)it / (double)(per_cycle > 1 ? per_cycle - 1 : 1);
            double T = T0 * pow(ratio, frac);
            int iv = (int)(xrand() % (uint64_t)m);
            int v = Slist[iv];
            /* conflict-focused: with prob 0.85 pick a conflicting selected vertex */
            if ((xrand() & 1023) < 870) {
                for (int tr = 0; tr < 200; tr++) {
                    int j = (int)(xrand() % (uint64_t)m);
                    if (nconf[Slist[j]] > 0) { iv = j; v = Slist[j]; break; }
                }
            }
            /* pick u unselected minimizing delta among K samples */
            int u = -1, bestdelta = 1000000;
            int got = 0; int tries = 0;
            while (got < K && tries < 100000) {
                int cand = (int)(xrand() % N);
                tries++;
                if (sel[cand]) continue;
                int adjc = adjacent(cand, v);
                int dc = (int)nconf[cand] - (int)nconf[v] - adjc;
                if (dc < bestdelta) { bestdelta = dc; u = cand; }
                got++;
                if (bestdelta <= -50) break;
            }
            if (u < 0) continue;
            int delta = bestdelta;
            int accept = 0;
            if (delta <= 0) accept = 1;
            else {
                double p = exp(-(double)delta / T);
                if (urand() < p) accept = 1;
            }
            if (accept) {
                /* remove v */
                sel[v] = 0;
                int *nv = neigh[v];
                for (int k = 0; k < DEG; k++) nconf[nv[k]]--;
                /* add u */
                sel[u] = 1;
                int *nu = neigh[u];
                for (int k = 0; k < DEG; k++) nconf[nu[k]]++;
                Slist[iv] = u;
                E += delta;
                if (E < bestE) {
                    /* defensive: recompute E exactly occasionally? delta should be exact */
                    bestE = E;
                    memcpy(bestSlist, Slist, sizeof(int)*m);
                    if (E == 0) {
                        char sp[512]; snprintf(sp, sizeof(sp), "%s_M%d_E0.txt", outprefix, m);
                        save_set(sp, Slist, m);
                        fprintf(log, "FOUND_E0 it=%ld cy=%d T=%.4f M=%d file=%s\n", global_it, cy, T, m, sp);
                        fflush(log);
                        fclose(log);
                        return 0;
                    }
                }
            }
            if ((global_it & 0xFFFFF) == 0) {
                fprintf(log, "it=%ld cy=%d T=%.4f E=%ld bestE=%ld\n", global_it, cy, T, E, bestE);
                fflush(log);
            }
        }
        /* at end of cycle, write best-so-far set */
        char bp[512]; snprintf(bp, sizeof(bp), "%s_M%d_best.txt", outprefix, m);
        save_set(bp, bestSlist, m);
        fprintf(log, "CYCLE_END cy=%d it=%ld E=%ld bestE=%ld file=%s\n", cy, global_it, E, bestE, bp);
        fflush(log);
        /* reheat from best if cycle ended worse strongly? keep current for SA continuity */
    }
    char bp[512]; snprintf(bp, sizeof(bp), "%s_M%d_best.txt", outprefix, m);
    save_set(bp, bestSlist, m);
    fprintf(log, "DONE bestE=%ld M=%d it=%ld file=%s\n", bestE, m, global_it, bp);
    fclose(log);
    return 0;
}
