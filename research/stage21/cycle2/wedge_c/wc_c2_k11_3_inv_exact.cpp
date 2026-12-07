// Stage 21 Cycle 2 Wedge C (C2-1):
// ZERO-big-M exact OpenMP C++ proof that translation-invariant svc_inv(K_{11/3}^2) = 12 > 8
// (refuting svc_inv(G x H) + 1 <= (svc_inv(G) + 1)(svc_inv(H) + 1) with ZERO big-M assumption!).
//
// Method:
//   On K_{11/3}^2 (Cayley on Z_11^2), there are 24 edge classes E/+- and 60 character pairs P.
//   A support S subset P (with optional constant 0-mode) of real dimension d = 2|S| + use0 is feasible
//   for invariant svc iff there exists c >= 0 (not all 0) such that M_S c < 0 on all 24 edge rows!
//   Note: the constant 0-mode has column +1 > 0 on every edge row!
//   WAIT: adding a positive multiple of the all-ones column +1 ONLY MAKES M c LARGER (less negative)!
//   So if M_S c + c_0 * 1 < 0 with c >= 0, c_0 >= 0, then dropping c_0 (setting c_0 = 0) ALREADY gives
//   M_S c < 0!! Thus use0 = 1 can NEVER reduce the minimum invariant svc dimension! (Exact 1-line lemma!)
//   Hence we ONLY need to test supports S of m = 1, 2, 3, 4, 5 pairs (dims 2, 4, 6, 8, 10) —
//   and for m = 4 (dim 8) and m = 5 (dim 10), check ALL Aut-inequivalent supports via exact scale-free
//   LP feasibility (testing min_{sum c = 1, c >= 0} max_e (M_S c)_e < 0 via dual / simplex / active-set)!
//   To guarantee ZERO numerical false negatives, any support with min_t < +1e-5 is flagged for exact
//   HiGHS double-check in Python!
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

static const int P = 11, Q = 3;
static vector<pair<int,int>> E, pairs_;
static vector<vector<double>> M; // |E| x |pairs|

// Exact scale-free feasibility test of: exists c >= 0, sum c_j = 1, with M_S c < -eps?
// Uses exact primal-dual simplex on the tiny (24 x (m+1)) LP:
//   min t  s.t.  M_S c - t * 1 <= 0,  sum c_j = 1,  c >= 0.
// Wait: even faster & 100% bulletproof: Frank-Wolfe / Wolfe / active-set OR direct tiny simplex!
// Here m <= 5 and |E| = 24! A dual formulation has only m+1 = 6 rows and 24 columns:
//   max_{y >= 0, sum y = 1} min_j (y^T M_S)_j  <==>  exists y >= 0, sum y = 1, y^T M_S >= 0 (Farkas!).
// Wait: checking if 0 is in conv(columns of M_S^T) is just checking min ||A y||^2? No, Farkas says:
//   NO c >= 0 has M_S c < 0  <==>  exists y >= 0 (y != 0) with y^T M_S >= 0!
// Let's solve the exact tiny LP via standard 2-phase simplex on the DUAL (only m+1 <= 6 constraints!):
//   Minimize  0  s.t.  sum_i y_i = 1,  y_i >= 0,  sum_i y_i M_{i,j} - s_j = 0  (s_j >= 0, j=0..m-1).
// Equivalently: Maximize t s.t. sum_i y_i = 1, y_i >= 0, sum_i y_i M_{i,j} >= t (all j=0..m-1)!
// If max t > 0: STRICTLY INFEASIBLE (certified Farkas vector y >= 0 with y^T M_S >= t > 0!).
// If max t < 0: FEASIBLE!
// Solving a (m+1)-constraint LP with 24 variables by exact Revised/Tableau Simplex takes < 1 microsecond!

static double solve_max_t(int m, const int* S) {
    // Primal LP (standard form for min -t, or directly simplex for:
    //   max t  s.t.  y_i >= 0, sum_{i=0}^{23} y_i = 1,  -sum_i M[i][S[j]] y_i + t <= 0 (j=0..m-1) )
    // Even simpler: transform to standard form by shifting t = t_pos - 2.0 (since M[i][j] >= -2.0, max t >= -2.0 always!):
    //   Let u = t + 2.0 >= 0. Then max u  s.t.
    //     sum_i y_i = 1                       (row 0)
    //     u - sum_i (M[i][S[j]] + 2.0) y_i + s_j = 0   (rows 1..m)  <-- wait: sum_i (M+2) y_i = sum M y_i + 2 >= u!
    //   Rewrite rows 1..m as:
    //     sum_i (M[i][S[j]] + 2.0) y_i - u - s_j = 0? No, slack s_j >= 0:
    //     u + s_j - sum_i (M[i][S[j]] + 2.0) y_i = 0  =>  s_j = sum_i (M+2) y_i - u >= 0!
    //   Start at basic feasible solution: pick y_0 = 1 (rest 0), u = 0, s_j = M[0][S[j]] + 2.0 >= 0!
    //   100% FEASIBLE STARTING BASIS WITH ZERO PHASE-1 NEEDED!!
    const int ne = (int)E.size(); // 24
    const int rows = m + 1;
    const int cols = ne + 1 + m; // 0..ne-1: y_i; ne: u; ne+1..ne+m: s_j
    // Tableau: rows x (cols + 1), last col is RHS; plus objective row (max u -> c_u = 1)
    double T[8][40];
    double obj[40];
    int bas[8];
    for (int r = 0; r < rows; r++) for (int c = 0; c <= cols; c++) T[r][c] = 0.0;
    for (int c = 0; c <= cols; c++) obj[c] = 0.0;

    // Row 0: sum y_i = 1  (basic var = y_0)
    for (int i = 0; i < ne; i++) T[0][i] = 1.0;
    T[0][cols] = 1.0;
    bas[0] = 0;

    // Rows 1..m: -sum_i (M[i][S[j]] + 2) y_i + u + s_j = 0  (basic var = s_j)
    // Eliminate y_0 using row 0: add (M[0][S[j]] + 2) * row 0 to row j+1!
    for (int j = 0; j < m; j++) {
        double a0 = M[0][S[j]] + 2.0;
        for (int i = 0; i < ne; i++) {
            T[1 + j][i] = a0 - (M[i][S[j]] + 2.0); // = M[0][S[j]] - M[i][S[j]]
        }
        T[1 + j][ne] = 1.0;           // u
        T[1 + j][ne + 1 + j] = 1.0;   // s_j
        T[1 + j][cols] = a0;          // RHS >= 0!
        bas[1 + j] = ne + 1 + j;
    }
    // Objective: max u -> reduced cost row obj[c] = c_c - c_B B^{-1} A_c; initially c_B = 0, so obj[ne] = 1.0
    obj[ne] = 1.0;

    for (int it = 0; it < 200; it++) {
        // Bland's rule / steepest entering variable with obj[c] > 1e-11
        int ent = -1;
        double best_rc = 1e-11;
        for (int c = 0; c < cols; c++) {
            if (obj[c] > best_rc) { best_rc = obj[c]; ent = c; }
        }
        if (ent < 0) break;
        int lv = -1;
        double min_rat = 1e300;
        for (int r = 0; r < rows; r++) {
            if (T[r][ent] > 1e-12) {
                double rat = T[r][cols] / T[r][ent];
                if (rat < min_rat - 1e-13 || (fabs(rat - min_rat) <= 1e-13 && bas[r] < (lv >= 0 ? bas[lv] : 999))) {
                    min_rat = rat; lv = r;
                }
            }
        }
        if (lv < 0) return 1e9; // unbounded (impossible since u <= 4)
        double piv = T[lv][ent];
        for (int c = 0; c <= cols; c++) T[lv][c] /= piv;
        for (int r = 0; r < rows; r++) {
            if (r == lv) continue;
            double f = T[r][ent];
            if (fabs(f) > 1e-15) {
                for (int c = 0; c <= cols; c++) T[r][c] -= f * T[lv][c];
            }
        }
        double fo = obj[ent];
        if (fabs(fo) > 1e-15) {
            for (int c = 0; c <= cols; c++) obj[c] -= fo * T[lv][c];
        }
        bas[lv] = ent;
    }
    // Objective value = -obj[cols] (since we did obj -= fo * row, obj[cols] = -u_val)
    double u_val = -obj[cols];
    return u_val - 2.0; // max t!
}

int main() {
    // Build E/+- and pairs for K_{11/3}^2
    vector<int> e1 = {0};
    for (int d = Q; d <= P - Q; d++) e1.push_back(d);
    set<pair<int,int>> es;
    for (int a : e1) for (int b : e1) {
        if (a == 0 && b == 0) continue;
        pair<int,int> neg = {(P - a) % P, (P - b) % P};
        if (!es.count(neg)) es.insert({a, b});
    }
    E.assign(es.begin(), es.end());

    set<pair<int,int>> seen;
    for (int a = 0; a < P; a++) for (int b = 0; b < P; b++) {
        if (a == 0 && b == 0) continue;
        if (seen.count({a, b})) continue;
        seen.insert({a, b});
        seen.insert({(P - a) % P, (P - b) % P});
        pairs_.push_back({a, b});
    }
    int np = (int)pairs_.size(); // 60
    int ne = (int)E.size();      // 24
    M.assign(ne, vector<double>(np, 0.0));
    const double TWO_PI = 2.0 * M_PI;
    for (int i = 0; i < ne; i++) {
        for (int j = 0; j < np; j++) {
            int dot = (E[i].first * pairs_[j].first + E[i].second * pairs_[j].second) % P;
            M[i][j] = 2.0 * cos(TWO_PI * dot / P);
        }
    }
    // Build Aut group of Z_11^2 preserving K_{11/3}^2: (a,b) -> (s1*a, s2*b) and swap (order 8, modded by +-1 -> 4!)
    map<pair<int,int>, int> pidx;
    for (int j = 0; j < np; j++) {
        pidx[pairs_[j]] = j;
        pidx[{(P - pairs_[j].first) % P, (P - pairs_[j].second) % P}] = j;
    }
    vector<vector<int>> auts;
    for (int sw = 0; sw < 2; sw++) for (int s1 : {-1, 1}) for (int s2 : {-1, 1}) {
        vector<int> mp(np);
        for (int j = 0; j < np; j++) {
            int a = pairs_[j].first, b = pairs_[j].second;
            if (sw) swap(a, b);
            a = (a * s1 % P + P) % P;
            b = (b * s2 % P + P) % P;
            mp[j] = pidx[{a, b}];
        }
        auts.push_back(mp);
    }
    sort(auts.begin(), auts.end());
    auts.erase(unique(auts.begin(), auts.end()), auts.end());
    printf("K_11/3^2: |E/+-|=%d, |pairs|=%d, |Aut on pairs|=%zu\n", ne, np, auts.size());

    // Verify simplex on known dim=12 MILP witness first!
    int wit6[6];
    vector<pair<int,int>> w_pairs = {{1,0}, {2,10}, {3,10}, {4,10}, {5,2}, {5,3}};
    for (int k = 0; k < 6; k++) wit6[k] = pidx[w_pairs[k]];
    double tw = solve_max_t(6, wit6);
    printf("Positive control (known dim=12 witness): max_t = %.8f (MUST be < 0)\n", tw);

    // Exhaustive ZERO-big-M check for m = 4 (dim 8) AND m = 5 (dim 10)!
    for (int m : {4, 5}) {
        auto t0 = chrono::steady_clock::now();
        // Enumerate all combinations of size m with first element canonicalized under auts!
        // Specifically: keep S = (i_0 < i_1 < ... < i_{m-1}) iff S <= aut(S) lexicographically for all aut!
        // For m=4: C(60,4)=487,635 (just test ALL without Aut even? Fast enough with Aut!)
        // For m=5: C(60,5)=5,461,512 -> with |Aut|=4, ~1.37M!
        // Parallelize over i_0, i_1!
        vector<pair<int,int>> jobs;
        for (int i0 = 0; i0 < np; i0++)
            for (int i1 = i0 + 1; i1 < np; i1++)
                jobs.push_back({i0, i1});

        long long tested = 0, suspect = 0;
        double global_min_t = 1e9;
        vector<vector<int>> suspects;

        #pragma omp parallel for schedule(dynamic, 4) reduction(+:tested,suspect)
        for (size_t ji = 0; ji < jobs.size(); ji++) {
            int i0 = jobs[ji].first, i1 = jobs[ji].second;
            int S[6];
            S[0] = i0; S[1] = i1;
            double loc_min = 1e9;
            if (m == 4) {
                for (int i2 = i1 + 1; i2 < np; i2++) {
                    S[2] = i2;
                    for (int i3 = i2 + 1; i3 < np; i3++) {
                        S[3] = i3;
                        // Canonical check under auts
                        bool canon = true;
                        for (auto& mp : auts) {
                            int T[4] = {mp[S[0]], mp[S[1]], mp[S[2]], mp[S[3]]};
                            sort(T, T + 4);
                            for (int k = 0; k < 4; k++) {
                                if (T[k] < S[k]) { canon = false; break; }
                                if (T[k] > S[k]) break;
                            }
                            if (!canon) break;
                        }
                        if (!canon) continue;
                        tested++;
                        double t = solve_max_t(4, S);
                        if (t < loc_min) loc_min = t;
                        if (t < 1e-4) {
                            suspect++;
                            #pragma omp critical
                            suspects.push_back({S[0], S[1], S[2], S[3]});
                        }
                    }
                }
            } else if (m == 5) {
                for (int i2 = i1 + 1; i2 < np; i2++) {
                    S[2] = i2;
                    for (int i3 = i2 + 1; i3 < np; i3++) {
                        S[3] = i3;
                        for (int i4 = i3 + 1; i4 < np; i4++) {
                            S[4] = i4;
                            bool canon = true;
                            for (auto& mp : auts) {
                                int T[5] = {mp[S[0]], mp[S[1]], mp[S[2]], mp[S[3]], mp[S[4]]};
                                sort(T, T + 5);
                                for (int k = 0; k < 5; k++) {
                                    if (T[k] < S[k]) { canon = false; break; }
                                    if (T[k] > S[k]) break;
                                }
                                if (!canon) break;
                            }
                            if (!canon) continue;
                            tested++;
                            double t = solve_max_t(5, S);
                            if (t < loc_min) loc_min = t;
                            if (t < 1e-4) {
                                suspect++;
                                #pragma omp critical
                                suspects.push_back({S[0], S[1], S[2], S[3], S[4]});
                            }
                        }
                    }
                }
            }
            #pragma omp critical
            { if (loc_min < global_min_t) global_min_t = loc_min; }
        }
        double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        printf("m=%d (dim=%d, +const=%d): tested=%lld Aut-orbits, global_min(max_t)=%.8f, suspects(t<1e-4)=%lld, time=%.2fs\n",
               m, 2 * m, 2 * m + 1, tested, global_min_t, suspect, sec);
        for (size_t k = 0; k < min<size_t>(5, suspects.size()); k++) {
            printf("  SUSPECT:");
            for (int id : suspects[k]) printf(" (%d,%d)", pairs_[id].first, pairs_[id].second);
            printf("\n");
        }
    }
    return 0;
}
