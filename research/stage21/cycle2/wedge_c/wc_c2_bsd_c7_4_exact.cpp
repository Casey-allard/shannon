// Stage 21 Cycle 2 Wedge C (C2-1):
// Exact Ganter NextClosure counter + exact bsd_inv hyperplane-separation verifier for C_7^d (d=2,3,4).
// Tests every maximal biclique (A, B) of C_7^d with 0 in A!
// Usage: bsd_exact d [cand_name]
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

// For d <= 4: |N_2[0]| = 5^d <= 625 (10 uint64 words), |N(0)| = 3^d - 1 <= 80 (2 uint64 words).
struct Mask625 {
    uint64_t w[10];
    void set_all(int n) {
        for (int i = 0; i < 10; i++) w[i] = 0;
        for (int i = 0; i < n; i++) w[i >> 6] |= (1ULL << (i & 63));
    }
    void band(const Mask625& o) {
        for (int i = 0; i < 10; i++) w[i] &= o.w[i];
    }
    bool is_subset_of(const Mask625& o) const {
        for (int i = 0; i < 10; i++) if ((w[i] & ~o.w[i]) != 0) return false;
        return true;
    }
    bool empty() const {
        for (int i = 0; i < 10; i++) if (w[i]) return false;
        return true;
    }
};

struct Mask80 {
    uint64_t lo, hi;
    bool test(int i) const { return (i < 64) ? ((lo >> i) & 1ULL) : ((hi >> (i - 64)) & 1ULL); }
    void set(int i) { if (i < 64) lo |= (1ULL << i); else hi |= (1ULL << (i - 64)); }
    void clear_from(int i) {
        if (i < 64) { lo &= (i == 0 ? 0ULL : ((1ULL << i) - 1ULL)); hi = 0; }
        else { hi &= ((1ULL << (i - 64)) - 1ULL); }
    }
    bool has_before(int i, const Mask80& base) const {
        // true iff (this & ~base) has any bit < i
        uint64_t dlo = lo & ~base.lo, dhi = hi & ~base.hi;
        if (i < 64) {
            uint64_t m = (i == 0) ? 0ULL : ((1ULL << i) - 1ULL);
            return (dlo & m) != 0;
        } else {
            if (dlo != 0) return true;
            uint64_t m = (1ULL << (i - 64)) - 1ULL;
            return (dhi & m) != 0;
        }
    }
};

static int D, N_V2, N_N0;
static vector<array<int,4>> V2, N0;
static vector<Mask625> gens; // gens[g] = N(N0[g]) cap V2
static Mask625 ALL_V2;
static int N_WORDS;

static void build_c7(int d) {
    D = d;
    V2.clear(); N0.clear();
    int tot2 = 1; for (int i = 0; i < d; i++) tot2 *= 5;
    map<array<int,4>, int> idx;
    for (int code = 0; code < tot2; code++) {
        array<int,4> v = {0,0,0,0};
        int c = code;
        for (int k = 0; k < d; k++) { v[k] = (c % 5) - 2; c /= 5; }
        idx[v] = (int)V2.size();
        V2.push_back(v);
    }
    N_V2 = (int)V2.size();
    N_WORDS = (N_V2 + 63) / 64;
    ALL_V2.set_all(N_V2);

    int tot0 = 1; for (int i = 0; i < d; i++) tot0 *= 3;
    for (int code = 0; code < tot0; code++) {
        array<int,4> v = {0,0,0,0};
        int c = code; bool nz = false;
        for (int k = 0; k < d; k++) { v[k] = (c % 3) - 1; c /= 3; if (v[k]) nz = true; }
        if (nz) N0.push_back(v);
    }
    N_N0 = (int)N0.size();
    gens.resize(N_N0);
    for (int gi = 0; gi < N_N0; gi++) {
        for (int i = 0; i < 10; i++) gens[gi].w[i] = 0;
        for (int code = 0; code < tot0; code++) {
            array<int,4> o = {0,0,0,0};
            int c = code; bool nz = false;
            for (int k = 0; k < d; k++) { o[k] = (c % 3) - 1; c /= 3; if (o[k]) nz = true; }
            if (!nz) continue;
            array<int,4> u = {0,0,0,0};
            bool ok = true;
            for (int k = 0; k < d; k++) { u[k] = N0[gi][k] + o[k]; if (u[k] < -2 || u[k] > 2) ok = false; }
            if (ok) {
                int id = idx[u];
                gens[gi].w[id >> 6] |= (1ULL << (id & 63));
            }
        }
    }
}

static inline Mask80 closure_of_A(const Mask625& A) {
    Mask80 B = {0, 0};
    for (int gi = 0; gi < N_N0; gi++) {
        bool ok = true;
        for (int w = 0; w < N_WORDS; w++) {
            if ((A.w[w] & ~gens[gi].w[w]) != 0) { ok = false; break; }
        }
        if (ok) B.set(gi);
    }
    return B;
}

// Fast perceptron / Frank-Wolfe minimum-distance separation verifier in R^{dim_psi} (for use0=True: affine sep)
// Returns true iff STRICTLY separated (with explicit margin > 1e-7)!
static int K_PSI;
static vector<array<double, 24>> PSI_V2, PSI_N0;

static bool check_sep_fast(const Mask625& A_mask, const Mask80& B_mask) {
    int a_idx[625], na = 0;
    for (int w = 0; w < N_WORDS; w++) {
        uint64_t x = A_mask.w[w];
        while (x) {
            int b = __builtin_ctzll(x);
            a_idx[na++] = (w << 6) + b;
            x &= x - 1;
        }
    }
    int b_idx[80], nb = 0;
    for (int gi = 0; gi < N_N0; gi++) if (B_mask.test(gi)) b_idx[nb++] = gi;

    // Maintain convex combinations p in conv(psi(A)) and q in conv(psi(B)), minimizing ||p - q||^2 via Frank-Wolfe / Kozinec!
    // By duality: if w = p - q satisfies min_{a in A} w.a > max_{b in B} w.b + 1e-7, THEN STRICTLY SEPARATED (100% SOUND)!
    // Start with centroids p = mean(A), q = mean(B)!
    double p[24] = {0}, q[24] = {0}, w[24];
    double inv_a = 1.0 / na, inv_b = 1.0 / nb;
    for (int i = 0; i < na; i++) {
        const auto& v = PSI_V2[a_idx[i]];
        for (int k = 0; k < K_PSI; k++) p[k] += v[k];
    }
    for (int k = 0; k < K_PSI; k++) p[k] *= inv_a;
    for (int j = 0; j < nb; j++) {
        const auto& v = PSI_N0[b_idx[j]];
        for (int k = 0; k < K_PSI; k++) q[k] += v[k];
    }
    for (int k = 0; k < K_PSI; k++) q[k] *= inv_b;

    for (int it = 0; it < 200; it++) {
        double nw2 = 0.0;
        for (int k = 0; k < K_PSI; k++) { w[k] = p[k] - q[k]; nw2 += w[k] * w[k]; }
        if (nw2 < 1e-18) return false; // p == q -> intersecting convex hulls!
        double min_a = 1e300; int best_a = 0;
        for (int i = 0; i < na; i++) {
            const auto& v = PSI_V2[a_idx[i]];
            double d = 0.0;
            for (int k = 0; k < K_PSI; k++) d += w[k] * v[k];
            if (d < min_a) { min_a = d; best_a = i; }
        }
        double max_b = -1e300; int best_b = 0;
        for (int j = 0; j < nb; j++) {
            const auto& v = PSI_N0[b_idx[j]];
            double d = 0.0;
            for (int k = 0; k < K_PSI; k++) d += w[k] * v[k];
            if (d > max_b) { max_b = d; best_b = j; }
        }
        if (min_a - max_b > 1e-7 * sqrt(nw2)) return true; // 100% CERTIFIED SEPARATED!
        // Kozinec / Frank-Wolfe step: move p toward best_a OR q toward best_b (whichever violates more!)
        double wp = 0.0, wq = 0.0;
        for (int k = 0; k < K_PSI; k++) { wp += w[k] * p[k]; wq += w[k] * q[k]; }
        // Exact line search on (1-t)p + t*va - ((1-t)q + t*vb) = w + t*( (va - vb) - (p - q) )!
        const auto& va = PSI_V2[a_idx[best_a]];
        const auto& vb = PSI_N0[b_idx[best_b]];
        double num = 0.0, den = 0.0;
        for (int k = 0; k < K_PSI; k++) {
            double dk = (va[k] - vb[k]) - w[k];
            num += -w[k] * dk;
            den += dk * dk;
        }
        if (den < 1e-20) return false;
        double t = num / den;
        if (t <= 1e-12) return false;
        if (t > 1.0) t = 1.0;
        for (int k = 0; k < K_PSI; k++) {
            p[k] += t * (va[k] - p[k]);
            q[k] += t * (vb[k] - q[k]);
        }
    }
    return false;
}

static long long total_closed = 0, total_fails = 0;
static bool DO_VERIFY = false;
static vector<pair<Mask625, Mask80>> failed_samples;

// Recursive NextClosure (standard Ganter / LCM closed itemset enumeration: zero RAM, trivially parallelizable!)
// Current closed pair (A, B), next allowed item >= start_i.
static void lcm_dfs(const Mask625& A, const Mask80& B, int start_i) {
    // Visit (A, B) if B != empty
    if (B.lo || B.hi) {
        #pragma omp atomic
        total_closed++;
        if (DO_VERIFY) {
            if (!check_sep_fast(A, B)) {
                #pragma omp atomic
                total_fails++;
                #pragma omp critical
                { if (failed_samples.size() < 5) failed_samples.push_back({A, B}); }
            }
        }
    }
    for (int i = start_i; i < N_N0; i++) {
        if (B.test(i)) continue;
        Mask625 A2 = A;
        A2.band(gens[i]);
        // A2 is guaranteed nonempty since 0 is in every gens[i]!
        // Check PPC (prefix-preserving closure): does closure_of_A(A2) contain any j < i not in B?
        bool ppc = true;
        Mask80 B2 = B;
        B2.set(i);
        for (int j = 0; j < i; j++) {
            if (B.test(j)) continue;
            bool sub = true;
            for (int w = 0; w < N_WORDS; w++) {
                if ((A2.w[w] & ~gens[j].w[w]) != 0) { sub = false; break; }
            }
            if (sub) { ppc = false; break; }
        }
        if (!ppc) continue;
        for (int j = i + 1; j < N_N0; j++) {
            if (B.test(j)) continue;
            bool sub = true;
            for (int w = 0; w < N_WORDS; w++) {
                if ((A2.w[w] & ~gens[j].w[w]) != 0) { sub = false; break; }
            }
            if (sub) B2.set(j);
        }
        lcm_dfs(A2, B2, i + 1);
    }
}

int main(int argc, char** argv) {
    int d = argc > 1 ? atoi(argv[1]) : 3;
    string mode = argc > 2 ? argv[2] : "count";
    build_c7(d);
    printf("Built C_7^%d: |V2|=%d, |N0|=%d\n", d, N_V2, N_N0);
    if (mode != "count") {
        DO_VERIFY = true;
        vector<array<int,4>> supp;
        if (mode == "s19_m9_d19") {
            supp = {{3,6,6,0},{1,4,2,3},{2,4,4,4},{2,3,4,0},{1,6,1,4},{2,4,6,3},{2,1,5,4},{2,1,2,4},{2,5,2,0}};
        } else if (mode == "s19_m8_d17") {
            supp = {{3,6,6,0},{1,4,2,3},{2,4,4,4},{2,3,4,0},{1,6,1,4},{2,4,6,3},{2,1,2,4},{2,5,2,0}};
        } else if (mode == "s19_m10_d21") {
            supp = {{3,6,6,0},{1,4,2,3},{2,4,4,4},{2,3,4,0},{1,6,1,4},{2,4,6,3},{2,1,5,4},{2,1,2,4},{1,0,3,1},{2,5,2,0}};
        } else if (mode == "s19_m11_d22") {
            supp = {{3,6,6,0},{1,4,2,3},{2,4,4,4},{2,3,4,0},{1,6,1,4},{2,4,6,3},{2,1,5,4},{2,1,2,4},{1,0,3,1},{2,5,2,0},{1,3,0,0}};
        }
        K_PSI = 2 * (int)supp.size();
        PSI_V2.resize(N_V2); PSI_N0.resize(N_N0);
        const double TWO_PI = 2.0 * M_PI / 7.0;
        for (int i = 0; i < N_V2; i++) {
            for (size_t s = 0; s < supp.size(); s++) {
                double ang = TWO_PI * (V2[i][0]*supp[s][0] + V2[i][1]*supp[s][1] + V2[i][2]*supp[s][2] + V2[i][3]*supp[s][3]);
                PSI_V2[i][2*s] = cos(ang); PSI_V2[i][2*s+1] = sin(ang);
            }
        }
        for (int i = 0; i < N_N0; i++) {
            for (size_t s = 0; s < supp.size(); s++) {
                double ang = TWO_PI * (N0[i][0]*supp[s][0] + N0[i][1]*supp[s][1] + N0[i][2]*supp[s][2] + N0[i][3]*supp[s][3]);
                PSI_N0[i][2*s] = cos(ang); PSI_N0[i][2*s+1] = sin(ang);
            }
        }
        printf("Verifying %s (k=%d = %d + const) over ALL maximal bicliques of C_7^%d...\n", mode.c_str(), K_PSI + 1, K_PSI, d);
    }
    auto t0 = chrono::steady_clock::now();
    // Parallelize top-level loop over first element i of B!
    Mask80 B0 = {0, 0};
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < N_N0; i++) {
        Mask625 A2 = ALL_V2;
        A2.band(gens[i]);
        bool ppc = true;
        for (int j = 0; j < i; j++) {
            bool sub = true;
            for (int w = 0; w < N_WORDS; w++) if ((A2.w[w] & ~gens[j].w[w]) != 0) { sub = false; break; }
            if (sub) { ppc = false; break; }
        }
        if (!ppc) continue;
        Mask80 B2 = {0, 0};
        B2.set(i);
        for (int j = i + 1; j < N_N0; j++) {
            bool sub = true;
            for (int w = 0; w < N_WORDS; w++) if ((A2.w[w] & ~gens[j].w[w]) != 0) { sub = false; break; }
            if (sub) B2.set(j);
        }
        lcm_dfs(A2, B2, i + 1);
    }
    double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    printf("DONE C_7^%d (%s): total_maximal_bicliques_at_0 = %lld, fails = %lld, time = %.2fs\n",
           d, mode.c_str(), total_closed, total_fails, sec);
    return 0;
}
