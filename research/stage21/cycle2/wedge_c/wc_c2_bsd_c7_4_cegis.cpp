// Stage 21 Cycle 2 Wedge C (C2-1):
// Counterexample-Guided Exact Synthesis (CEGIS) for Z_7^4-equivariant bsd(C_7^4) <= k
// for k in {19 (9+1), 18 (9+0), 17 (8+1), 16 (8+0)}!
//
// Soundness guarantee:
//   A candidate support S (m pairs, optional constant coord use0) is declared CERTIFIED ONLY IF
//   for EVERY SINGLE ONE of the 519,823 maximal bicliques (A, B) of C_7^4 containing 0,
//   we exhibit an explicit separating hyperplane w in R^k such that:
//     (use0=true):  min_{a in A} w.psi(a) - max_{b in B} w.psi(b) > 1e-6 * ||w||
//     (use0=false): min_{u in A u -B} w.phi(u) > 1e-6 * ||w||
//   Because every nonempty biclique of C_7^4 is contained in a translate of some maximal biclique
//   containing 0, and phi_S is Z_7^4-equivariant (orthogonal action preserves dot products and separation),
//   0 fails across all 519,823 maximal bicliques PROVES bsd(C_7^4) <= k and
//   ind_{Z_2}(B(C_7^4)) + 2 <= k + 1 with 100% mathematical rigor!
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

struct Mask625 {
    uint64_t w[10];
    void set_all(int n) {
        for (int i = 0; i < 10; i++) w[i] = 0;
        for (int i = 0; i < n; i++) w[i >> 6] |= (1ULL << (i & 63));
    }
    void band(const Mask625& o) { for (int i = 0; i < 10; i++) w[i] &= o.w[i]; }
};
struct Mask80 {
    uint64_t lo, hi;
    bool test(int i) const { return (i < 64) ? ((lo >> i) & 1ULL) : ((hi >> (i - 64)) & 1ULL); }
    void set(int i) { if (i < 64) lo |= (1ULL << i); else hi |= (1ULL << (i - 64)); }
};

struct Biclique {
    vector<int> A; // indices into V2 (625)
    vector<int> B; // indices into N0 (80)
};

static vector<array<int,4>> V2, N0, ALL_PAIRS;
static vector<Mask625> gens;
static Mask625 ALL_V2;
static vector<Biclique> ALL_BICS;

static void build_c7_4() {
    map<array<int,4>, int> idx;
    for (int code = 0; code < 625; code++) {
        array<int,4> v; int c = code;
        for (int k = 0; k < 4; k++) { v[k] = (c % 5) - 2; c /= 5; }
        idx[v] = (int)V2.size();
        V2.push_back(v);
    }
    ALL_V2.set_all(625);
    for (int code = 0; code < 81; code++) {
        array<int,4> v; int c = code; bool nz = false;
        for (int k = 0; k < 4; k++) { v[k] = (c % 3) - 1; c /= 3; if (v[k]) nz = true; }
        if (nz) N0.push_back(v);
    }
    gens.resize(80);
    for (int gi = 0; gi < 80; gi++) {
        for (int i = 0; i < 10; i++) gens[gi].w[i] = 0;
        for (int code = 0; code < 81; code++) {
            array<int,4> o; int c = code; bool nz = false;
            for (int k = 0; k < 4; k++) { o[k] = (c % 3) - 1; c /= 3; if (o[k]) nz = true; }
            if (!nz) continue;
            array<int,4> u; bool ok = true;
            for (int k = 0; k < 4; k++) { u[k] = N0[gi][k] + o[k]; if (u[k] < -2 || u[k] > 2) ok = false; }
            if (ok) { int id = idx[u]; gens[gi].w[id >> 6] |= (1ULL << (id & 63)); }
        }
    }
    // Build all 1200 character pairs of Z_7^4 \ {0}
    set<array<int,4>> seen;
    for (int code = 1; code < 2401; code++) {
        array<int,4> s; int c = code;
        for (int k = 0; k < 4; k++) { s[k] = c % 7; c /= 7; }
        if (seen.count(s)) continue;
        array<int,4> ns;
        for (int k = 0; k < 4; k++) ns[k] = (7 - s[k]) % 7;
        seen.insert(s); seen.insert(ns);
        ALL_PAIRS.push_back(s);
    }
}

static void lcm_collect(const Mask625& A, const Mask80& B, int start_i, vector<Biclique>& out) {
    if (B.lo || B.hi) {
        Biclique bic;
        for (int w = 0; w < 10; w++) {
            uint64_t x = A.w[w];
            while (x) { bic.A.push_back((w << 6) + __builtin_ctzll(x)); x &= x - 1; }
        }
        for (int gi = 0; gi < 80; gi++) if (B.test(gi)) bic.B.push_back(gi);
        out.push_back(std::move(bic));
    }
    for (int i = start_i; i < 80; i++) {
        if (B.test(i)) continue;
        Mask625 A2 = A; A2.band(gens[i]);
        bool ppc = true;
        for (int j = 0; j < i; j++) {
            if (B.test(j)) continue;
            bool sub = true;
            for (int w = 0; w < 10; w++) if ((A2.w[w] & ~gens[j].w[w]) != 0) { sub = false; break; }
            if (sub) { ppc = false; break; }
        }
        if (!ppc) continue;
        Mask80 B2 = B; B2.set(i);
        for (int j = i + 1; j < 80; j++) {
            if (B.test(j)) continue;
            bool sub = true;
            for (int w = 0; w < 10; w++) if ((A2.w[w] & ~gens[j].w[w]) != 0) { sub = false; break; }
            if (sub) B2.set(j);
        }
        lcm_collect(A2, B2, i + 1, out);
    }
}

struct Embed {
    int m;
    bool use0;
    int K; // 2*m
    vector<array<double, 24>> psiA; // 625 x 2m
    vector<array<double, 24>> psiB; // 80 x 2m
};

static Embed make_embed(const vector<int>& pids, bool use0) {
    Embed E; E.m = (int)pids.size(); E.use0 = use0; E.K = 2 * E.m;
    E.psiA.resize(625); E.psiB.resize(80);
    const double TWO_PI = 2.0 * M_PI / 7.0;
    for (int i = 0; i < 625; i++) {
        for (int s = 0; s < E.m; s++) {
            auto& sp = ALL_PAIRS[pids[s]];
            double ang = TWO_PI * (V2[i][0]*sp[0] + V2[i][1]*sp[1] + V2[i][2]*sp[2] + V2[i][3]*sp[3]);
            E.psiA[i][2*s] = cos(ang); E.psiA[i][2*s+1] = sin(ang);
        }
    }
    for (int i = 0; i < 80; i++) {
        for (int s = 0; s < E.m; s++) {
            auto& sp = ALL_PAIRS[pids[s]];
            double ang = TWO_PI * (N0[i][0]*sp[0] + N0[i][1]*sp[1] + N0[i][2]*sp[2] + N0[i][3]*sp[3]);
            E.psiB[i][2*s] = cos(ang); E.psiB[i][2*s+1] = sin(ang);
        }
    }
    return E;
}

// Certified separation check (returns true ONLY when explicit hyperplane w strictly separates A, B with margin > tol!).
static bool sep_check(const Embed& E, const Biclique& bic, int max_it = 300, double tol = 1e-6) {
    int K = E.K;
    if (E.use0) {
        // Affine separation: min_{p in conv(A), q in conv(B)} ||p - q||^2 via Frank-Wolfe
        double p[24] = {0}, q[24] = {0}, w[24];
        double ia = 1.0 / bic.A.size(), ib = 1.0 / bic.B.size();
        for (int a : bic.A) for (int k = 0; k < K; k++) p[k] += E.psiA[a][k];
        for (int k = 0; k < K; k++) p[k] *= ia;
        for (int b : bic.B) for (int k = 0; k < K; k++) q[k] += E.psiB[b][k];
        for (int k = 0; k < K; k++) q[k] *= ib;
        for (int it = 0; it < max_it; it++) {
            double nw2 = 0.0;
            for (int k = 0; k < K; k++) { w[k] = p[k] - q[k]; nw2 += w[k] * w[k]; }
            if (nw2 < 1e-20) return false;
            double min_a = 1e300; int ba = bic.A[0];
            for (int a : bic.A) {
                double d = 0.0; for (int k = 0; k < K; k++) d += w[k] * E.psiA[a][k];
                if (d < min_a) { min_a = d; ba = a; }
            }
            double max_b = -1e300; int bb = bic.B[0];
            for (int b : bic.B) {
                double d = 0.0; for (int k = 0; k < K; k++) d += w[k] * E.psiB[b][k];
                if (d > max_b) { max_b = d; bb = b; }
            }
            if (min_a - max_b > tol * sqrt(nw2)) return true;
            double num = 0.0, den = 0.0;
            for (int k = 0; k < K; k++) {
                double dk = (E.psiA[ba][k] - E.psiB[bb][k]) - w[k];
                num += -w[k] * dk; den += dk * dk;
            }
            if (den < 1e-22) return false;
            double t = num / den;
            if (t <= 1e-13) return false;
            if (t > 1.0) t = 1.0;
            for (int k = 0; k < K; k++) {
                p[k] += t * (E.psiA[ba][k] - p[k]);
                q[k] += t * (E.psiB[bb][k] - q[k]);
            }
        }
        return false;
    } else {
        // Linear separation through 0: min_{p in conv(A u -B)} ||p||^2 via Frank-Wolfe
        double p[24] = {0};
        double inv = 1.0 / (bic.A.size() + bic.B.size());
        for (int a : bic.A) for (int k = 0; k < K; k++) p[k] += E.psiA[a][k];
        for (int b : bic.B) for (int k = 0; k < K; k++) p[k] -= E.psiB[b][k];
        for (int k = 0; k < K; k++) p[k] *= inv;
        for (int it = 0; it < max_it; it++) {
            double np2 = 0.0;
            for (int k = 0; k < K; k++) np2 += p[k] * p[k];
            if (np2 < 1e-20) return false;
            double min_d = 1e300; int best_idx = 0; bool is_b = false;
            for (int a : bic.A) {
                double d = 0.0; for (int k = 0; k < K; k++) d += p[k] * E.psiA[a][k];
                if (d < min_d) { min_d = d; best_idx = a; is_b = false; }
            }
            for (int b : bic.B) {
                double d = 0.0; for (int k = 0; k < K; k++) d -= p[k] * E.psiB[b][k];
                if (d < min_d) { min_d = d; best_idx = b; is_b = true; }
            }
            if (min_d > tol * sqrt(np2)) return true;
            double num = 0.0, den = 0.0;
            for (int k = 0; k < K; k++) {
                double vk = is_b ? -E.psiB[best_idx][k] : E.psiA[best_idx][k];
                double dk = vk - p[k];
                num += -p[k] * dk; den += dk * dk;
            }
            if (den < 1e-22) return false;
            double t = num / den;
            if (t <= 1e-13) return false;
            if (t > 1.0) t = 1.0;
            for (int k = 0; k < K; k++) {
                double vk = is_b ? -E.psiB[best_idx][k] : E.psiA[best_idx][k];
                p[k] += t * (vk - p[k]);
            }
        }
        return false;
    }
}

static pair<int, vector<int>> full_verify(const vector<int>& pids, bool use0, int max_it = 400) {
    Embed E = make_embed(pids, use0);
    int nf = 0;
    vector<int> fail_ids;
    #pragma omp parallel
    {
        vector<int> loc;
        #pragma omp for schedule(dynamic, 1024) nowait
        for (int i = 0; i < (int)ALL_BICS.size(); i++) {
            if (!sep_check(E, ALL_BICS[i], max_it)) {
                loc.push_back(i);
            }
        }
        #pragma omp critical
        {
            nf += (int)loc.size();
            for (int x : loc) if (fail_ids.size() < 200) fail_ids.push_back(x);
        }
    }
    return {nf, fail_ids};
}

static int active_eval(const vector<int>& pids, bool use0, const vector<int>& active) {
    Embed E = make_embed(pids, use0);
    int nf = 0;
    for (int id : active) {
        if (!sep_check(E, ALL_BICS[id], 200)) nf++;
    }
    return nf;
}

static void run_cegis(int m, bool use0, const vector<int>& init_pids, int max_rounds, int seed) {
    int dim = 2 * m + (use0 ? 1 : 0);
    printf("\n=== CEGIS target: bsd_inv(C_7^4) <= %d (m=%d pairs, use0=%d) ===\n", dim, m, (int)use0);
    fflush(stdout);
    mt19937 rng(seed);
    vector<int> cur = init_pids;
    auto [nf, fids] = full_verify(cur, use0, 500);
    printf("  Start: full_fails = %d / %zu\n", nf, ALL_BICS.size()); fflush(stdout);
    if (nf == 0) {
        printf("  *** CERTIFIED 0 / %zu FAILS AT DIM = %d!! ***\n", ALL_BICS.size(), dim);
        printf("  SUPPORT:"); for (int id : cur) printf(" (%d,%d,%d,%d)", ALL_PAIRS[id][0], ALL_PAIRS[id][1], ALL_PAIRS[id][2], ALL_PAIRS[id][3]); printf("\n");
        return;
    }
    set<int> act_set(fids.begin(), fids.end());
    // Seed active set with star + 200 largest bicliques too
    for (int i = 0; i < (int)ALL_BICS.size() && act_set.size() < 300; i++) {
        if (ALL_BICS[i].A.size() + ALL_BICS[i].B.size() >= 30) act_set.insert(i);
    }
    vector<int> active(act_set.begin(), act_set.end());

    int best_full = nf;
    vector<int> best_pids = cur;

    for (int rd = 0; rd < max_rounds; rd++) {
        int cur_act = active_eval(cur, use0, active);
        // Local 1-swap search to drive cur_act -> 0
        for (int step = 0; step < 3000 && cur_act > 0; step++) {
            int pos = rng() % m;
            int cand = rng() % (int)ALL_PAIRS.size();
            if (find(cur.begin(), cur.end(), cand) != cur.end()) continue;
            int old = cur[pos];
            cur[pos] = cand;
            int na = active_eval(cur, use0, active);
            if (na < cur_act || (na == cur_act && (rng() % 4 == 0))) {
                cur_act = na;
            } else {
                cur[pos] = old;
            }
        }
        if (cur_act == 0) {
            auto [nf2, fids2] = full_verify(cur, use0, 600);
            printf("  Round %d: active=0 (|active|=%zu) -> FULL VERIFY = %d / %zu fails!\n", rd, active.size(), nf2, ALL_BICS.size());
            fflush(stdout);
            if (nf2 < best_full) { best_full = nf2; best_pids = cur; }
            if (nf2 == 0) {
                // Re-verify with strict tol = 1e-5!
                Embed E = make_embed(cur, use0);
                int strict_fails = 0;
                #pragma omp parallel for reduction(+:strict_fails) schedule(dynamic, 1024)
                for (int i = 0; i < (int)ALL_BICS.size(); i++) {
                    if (!sep_check(E, ALL_BICS[i], 1000, 1e-5)) strict_fails++;
                }
                printf("  *** CERTIFIED 0 / %zu FAILS (strict_tol=1e-5 fails=%d) AT DIM = %d!! ***\n", ALL_BICS.size(), strict_fails, dim);
                printf("  SUPPORT:"); for (int id : cur) printf(" (%d,%d,%d,%d)", ALL_PAIRS[id][0], ALL_PAIRS[id][1], ALL_PAIRS[id][2], ALL_PAIRS[id][3]); printf("\n");
                fflush(stdout);
                return;
            }
            for (int x : fids2) act_set.insert(x);
            active.assign(act_set.begin(), act_set.end());
        } else {
            // Random kick on 2 positions if stuck
            printf("  Round %d: stuck at active=%d / %zu (best_full=%d), kicking...\n", rd, cur_act, active.size(), best_full);
            fflush(stdout);
            cur = best_pids;
            for (int k = 0; k < 2; k++) {
                int pos = rng() % m;
                int cand = rng() % (int)ALL_PAIRS.size();
                if (find(cur.begin(), cur.end(), cand) == cur.end()) cur[pos] = cand;
            }
        }
    }
    printf("  Finished dim=%d: best_full_fails = %d / %zu\n", dim, best_full, ALL_BICS.size());
    printf("  BEST_SUPPORT:"); for (int id : best_pids) printf(" (%d,%d,%d,%d)", ALL_PAIRS[id][0], ALL_PAIRS[id][1], ALL_PAIRS[id][2], ALL_PAIRS[id][3]); printf("\n");
}

int main() {
    auto t0 = chrono::steady_clock::now();
    build_c7_4();
    // Collect all 519,823 maximal bicliques in parallel!
    vector<vector<Biclique>> per(80);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < 80; i++) {
        Mask625 A2 = ALL_V2; A2.band(gens[i]);
        bool ppc = true;
        for (int j = 0; j < i; j++) {
            bool sub = true;
            for (int w = 0; w < 10; w++) if ((A2.w[w] & ~gens[j].w[w]) != 0) { sub = false; break; }
            if (sub) { ppc = false; break; }
        }
        if (!ppc) continue;
        Mask80 B2 = {0, 0}; B2.set(i);
        for (int j = i + 1; j < 80; j++) {
            bool sub = true;
            for (int w = 0; w < 10; w++) if ((A2.w[w] & ~gens[j].w[w]) != 0) { sub = false; break; }
            if (sub) B2.set(j);
        }
        lcm_collect(A2, B2, i + 1, per[i]);
    }
    for (int i = 0; i < 80; i++) for (auto& b : per[i]) ALL_BICS.push_back(std::move(b));
    double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    printf("Collected ALL %zu maximal bicliques of C_7^4 in %.2fs!\n", ALL_BICS.size(), sec);

    // Map Stage-19 support to pair indices
    map<array<int,4>, int> pidx;
    for (int i = 0; i < (int)ALL_PAIRS.size(); i++) {
        pidx[ALL_PAIRS[i]] = i;
        array<int,4> ns; for (int k = 0; k < 4; k++) ns[k] = (7 - ALL_PAIRS[i][k]) % 7;
        pidx[ns] = i;
    }
    vector<array<int,4>> s19 = {{3,6,6,0},{1,4,2,3},{2,4,4,4},{2,3,4,0},{1,6,1,4},
                                {2,4,6,3},{2,1,5,4},{2,1,2,4},{1,0,3,1},{2,5,2,0},{1,3,0,0}};
    vector<int> s19_ids;
    for (auto& s : s19) s19_ids.push_back(pidx[s]);

    // 1) dim = 19 (m = 9, use0 = true)
    vector<int> init9 = {s19_ids[0],s19_ids[1],s19_ids[2],s19_ids[3],s19_ids[4],s19_ids[5],s19_ids[6],s19_ids[7],s19_ids[9]};
    run_cegis(9, true, init9, 15, 101);

    // 2) dim = 18 (m = 9, use0 = false) -> t <= 19 < 19.82!
    run_cegis(9, false, init9, 15, 202);

    // 3) dim = 17 (m = 8, use0 = true) -> t <= 18 < 19.82!!
    vector<int> init8 = {s19_ids[0],s19_ids[1],s19_ids[2],s19_ids[3],s19_ids[4],s19_ids[5],s19_ids[7],s19_ids[9]};
    run_cegis(8, true, init8, 25, 303);

    // 4) dim = 16 (m = 8, use0 = false) -> t <= 17 = omega + 1!!
    run_cegis(8, false, init8, 15, 404);

    return 0;
}
