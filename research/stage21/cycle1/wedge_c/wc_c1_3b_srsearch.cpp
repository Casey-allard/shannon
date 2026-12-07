// Stage 21 C1 Wedge C, Strike 3B: exact F_p search for indep_zero 3-tensors with slice rank < minrk.
//
// indep_zero (Stage 20, Wedge B): T(u,u,u) != 0 for all u; T(v) = 0 whenever range(v) is an
// independent set of size >= 2. Slice-rank decomposition with coordinate subspaces U1,U2,U3:
//   T in L = U1 (x) F^n (x) F^n  +  F^n (x) U2 (x) F^n  +  F^n (x) F^n (x) U3.
// Gauge: T -> a(x)b(y)c(z)T with a b c = 1/T_diag on the diagonal, so WLOG T(u,u,u) = 1.
//   b, c normalise U2, U3 (per-column first-nonzero = 1 normal form; 0/1 for dim 1);
//   U1 absorbs a and is enumerated in full.
// Feasibility of "SR <= r1+r2+r3 with these U's" = linear system over F_p on the constrained
// index set P = {diag} u {independent-range triples}: T|_P = e (1 on diag, 0 elsewhere).
//
// Two-type (r3 = 0): the system splits per z (lemma C-B1): for each z there must be
//   M_z = sum_i f_i (x) g_i + sum_j h_j (x) f'_j  restricted to S_z = {z} u nonnbrs(z)
// with M_z(z,z) = 1 and M_z = 0 on pairs of S_z that are equal or non-adjacent (except (z,z)).
// Mode "full" re-checks with the global elimination (cross-validation).
//
// Usage: wc_c1_3b_srsearch GRAPH p r1 r2 r3 [variant] [maxprint]
//   GRAPH in {C5,C7,C7c,C9,C9c,PET,C5C5}; variant in {A,B,full}.
//   A: U1 full dim r1, U2 normalised dim r2 (Aut-reduced if r2 == 1), U3 normalised (3-type).
//   B: (two-type only) U1 full dim r1 Aut-reduced (needs r1 == 1), U2 normalised dim r2.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

static int n, p;
static vector<vector<char>> adj;
static vector<int> Pidx;
static int m;
static int inv_[64];

static inline int md(int a) { a %= p; return a < 0 ? a + p : a; }

static bool indepRange(int a, int b, int c) {
    int v[3] = {a, b, c};
    set<int> s(v, v + 3);
    if (s.size() < 2) return false;
    vector<int> w(s.begin(), s.end());
    for (size_t i = 0; i < w.size(); i++)
        for (size_t j = i + 1; j < w.size(); j++)
            if (adj[w[i]][w[j]]) return false;
    return true;
}

static void buildGraph(const string& g) {
    auto cyc = [&](int N, bool comp) {
        n = N; adj.assign(n, vector<char>(n, 0));
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (i != j) {
            int d = (i - j + n) % n; bool e = (d == 1 || d == n - 1);
            adj[i][j] = comp ? !e : e;
        }
    };
    if (g == "C5") cyc(5, false);
    else if (g == "C7") cyc(7, false);
    else if (g == "C7c") cyc(7, true);
    else if (g == "C9") cyc(9, false);
    else if (g == "C9c") cyc(9, true);
    else if (g == "PET") {
        n = 10; adj.assign(n, vector<char>(n, 0));
        vector<pair<int,int>> pr;
        for (int a = 0; a < 5; a++) for (int b = a + 1; b < 5; b++) pr.push_back({a, b});
        for (int i = 0; i < 10; i++) for (int j = 0; j < 10; j++) if (i != j) {
            auto A = pr[i], B = pr[j];
            adj[i][j] = (A.first != B.first && A.first != B.second && A.second != B.first && A.second != B.second);
        }
    } else if (g == "C5C5") {  // disjoint union of two C5
        n = 10; adj.assign(n, vector<char>(n, 0));
        for (int c = 0; c < 2; c++) for (int i = 0; i < 5; i++) {
            int a = 5 * c + i, b = 5 * c + (i + 1) % 5; adj[a][b] = adj[b][a] = 1;
        }
    } else { fprintf(stderr, "unknown graph\n"); exit(1); }
}

// ---------- automorphisms ----------
static vector<vector<int>> autos;
static void buildAutos() {
    vector<int> perm(n); iota(perm.begin(), perm.end(), 0);
    do {
        bool ok = true;
        for (int i = 0; i < n && ok; i++) for (int j = i + 1; j < n; j++)
            if (adj[i][j] != adj[perm[i]][perm[j]]) { ok = false; break; }
        if (ok) autos.push_back(perm);
    } while (next_permutation(perm.begin(), perm.end()));
}

// ---------- subspace enumeration ----------
typedef vector<vector<int>> Basis;  // r rows of length n
static void enumRREF(int r, bool normalised, vector<Basis>& out) {
    if (r == 0) { out.push_back(Basis()); return; }
    vector<int> piv(r);
    function<void(int,int)> choose = [&](int i, int start) {
        if (i == r) {
            // free positions per column
            vector<int> isPiv(n, -1);
            for (int k = 0; k < r; k++) isPiv[piv[k]] = k;
            // columns: for non-pivot column j, rows with piv[k] < j can be nonzero
            vector<vector<vector<int>>> colOpts(n);
            for (int j = 0; j < n; j++) {
                if (isPiv[j] >= 0) continue;
                int t = 0; while (t < r && piv[t] < j) t++;
                // all vectors of length t (rows 0..t-1)
                vector<int> v(t, 0);
                long long tot = 1; for (int q = 0; q < t; q++) tot *= p;
                for (long long code = 0; code < tot; code++) {
                    long long c = code; for (int q = 0; q < t; q++) { v[q] = c % p; c /= p; }
                    if (normalised) {
                        int fnz = -1; for (int q = 0; q < t; q++) if (v[q]) { fnz = q; break; }
                        if (fnz >= 0 && v[fnz] != 1) continue;
                    }
                    colOpts[j].push_back(v);
                }
            }
            vector<int> nonp; for (int j = 0; j < n; j++) if (isPiv[j] < 0) nonp.push_back(j);
            vector<size_t> ctr(nonp.size(), 0);
            while (true) {
                Basis B(r, vector<int>(n, 0));
                for (int k = 0; k < r; k++) B[k][piv[k]] = 1;
                for (size_t q = 0; q < nonp.size(); q++) {
                    auto& v = colOpts[nonp[q]][ctr[q]];
                    for (size_t k = 0; k < v.size(); k++) B[k][nonp[q]] = v[k];
                }
                out.push_back(B);
                size_t q = 0;
                while (q < nonp.size()) { if (++ctr[q] < colOpts[nonp[q]].size()) break; ctr[q] = 0; q++; }
                if (q == nonp.size()) break;
            }
            return;
        }
        for (int c = start; c < n; c++) { piv[i] = c; choose(i + 1, c + 1); }
    };
    choose(0, 0);
}

// canonical form of a projective point (dim-1 basis) under a permutation: scale first nonzero to 1
static vector<int> projNorm(const vector<int>& v) {
    vector<int> w = v; int f = -1;
    for (int i = 0; i < n; i++) if (w[i]) { f = i; break; }
    int s = inv_[w[f]]; for (auto& x : w) x = x * s % p; return w;
}
static vector<int> permVec(const vector<int>& v, const vector<int>& g) {
    vector<int> w(n); for (int i = 0; i < n; i++) w[g[i]] = v[i]; return w;
}

// ---------- linear algebra ----------
// consistency of augmented system: rows of length C+1 (last = rhs)
static bool consistent(vector<vector<int>>& A, int C) {
    int R = A.size(), row = 0;
    for (int col = 0; col < C && row < R; col++) {
        int pr = -1; for (int i = row; i < R; i++) if (A[i][col]) { pr = i; break; }
        if (pr < 0) continue;
        swap(A[pr], A[row]);
        int s = inv_[A[row][col]];
        for (int k = col; k <= C; k++) A[row][k] = A[row][k] * s % p;
        for (int i = 0; i < R; i++) if (i != row && A[i][col]) {
            int f = A[i][col];
            for (int k = col; k <= C; k++) A[i][k] = md(A[i][k] - f * A[row][k]);
        }
        row++;
    }
    for (int i = row; i < R; i++) if (A[i][C]) return false;
    return true;
}

// local two-type check at vertex z
static vector<vector<int>> Sz;
static bool localOK(int z, const Basis& U1, const Basis& U2) {
    const vector<int>& S = Sz[z]; int s = S.size();
    int r1 = U1.size(), r2 = U2.size(); int C = (r1 + r2) * s;
    vector<vector<int>> A;
    for (int a = 0; a < s; a++) for (int b = 0; b < s; b++) {
        int x = S[a], y = S[b];
        if (x != y && adj[x][y]) continue;  // free entry
        vector<int> row(C + 1, 0);
        // sum_i f_i(x) g_i(y): unknown g_i(y) index i*s + b
        for (int i = 0; i < r1; i++) row[i * s + b] = U1[i][x];
        // sum_j h_j(x) f'_j(y): unknown h_j(x) index (r1+j)*s + a
        for (int j = 0; j < r2; j++) row[(r1 + j) * s + a] = md(row[(r1 + j) * s + a] + U2[j][y]);
        row[C] = (x == z && y == z) ? 1 : 0;
        A.push_back(row);
    }
    return consistent(A, C);
}
static bool twoTypeOK(const Basis& U1, const Basis& U2) {
    for (int z = 0; z < n; z++) if (!localOK(z, U1, U2)) return false;
    return true;
}

// full elimination check
static bool fullOK(const Basis& U1, const Basis& U2, const Basis& U3) {
    vector<vector<int>> basis; vector<int> pivAt(m, -1);
    auto reduce = [&](vector<int>& v) -> bool {  // returns true if v became zero
        for (int pos = 0; pos < m; pos++) {
            if (!v[pos]) continue;
            if (pivAt[pos] < 0) {
                int s = inv_[v[pos]]; for (int k = pos; k < m; k++) v[k] = v[k] * s % p;
                pivAt[pos] = basis.size(); basis.push_back(v); return false;
            }
            const vector<int>& b = basis[pivAt[pos]]; int f = v[pos];
            for (int k = pos; k < m; k++) if (b[k]) v[k] = md(v[k] - f * b[k]);
        }
        return true;
    };
    const Basis* Us[3] = {&U1, &U2, &U3};
    for (int k = 0; k < 3; k++) for (auto& u : *Us[k]) for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) {
        vector<int> v(m, 0); bool nz = false;
        for (int x = 0; x < n; x++) {
            if (!u[x]) continue;
            int t[3]; t[k] = x; t[(k + 1) % 3] = a; t[(k + 2) % 3] = b;
            // order: coordinate k gets x; the other two coordinates get (a,b) in increasing coordinate order
            int o1 = (k == 0) ? 1 : 0, o2 = (k == 2) ? 1 : 2;
            int tt[3]; tt[k] = x; tt[o1] = a; tt[o2] = b;
            int id = Pidx[(tt[0] * n + tt[1]) * n + tt[2]];
            if (id >= 0) { v[id] = u[x]; nz = true; }
        }
        if (nz) reduce(v);
    }
    vector<int> e(m, 0);
    for (int u = 0; u < n; u++) e[Pidx[(u * n + u) * n + u]] = 1;
    // check e in span: reduce without inserting
    for (int pos = 0; pos < m; pos++) {
        if (!e[pos]) continue;
        if (pivAt[pos] < 0) return false;
        const vector<int>& b = basis[pivAt[pos]]; int f = e[pos];
        for (int k = pos; k < m; k++) if (b[k]) e[k] = md(e[k] - f * b[k]);
    }
    return true;
}

static string basisStr(const Basis& B) {
    string s = "[";
    for (size_t i = 0; i < B.size(); i++) {
        s += "["; for (int j = 0; j < n; j++) { s += to_string(B[i][j]); if (j + 1 < n) s += ","; } s += "]";
        if (i + 1 < B.size()) s += ",";
    }
    return s + "]";
}

int main(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
    string g = argv[1]; p = atoi(argv[2]);
    int r1 = atoi(argv[3]), r2 = atoi(argv[4]), r3 = atoi(argv[5]);
    string variant = argc > 6 ? argv[6] : "A";
    int maxprint = argc > 7 ? atoi(argv[7]) : 5;
    for (int a = 1; a < p; a++) for (int b = 1; b < p; b++) if (a * b % p == 1) inv_[a] = b;
    buildGraph(g);
    buildAutos();
    Pidx.assign(n * n * n, -1); m = 0;
    for (int x = 0; x < n; x++) for (int y = 0; y < n; y++) for (int z = 0; z < n; z++)
        if ((x == y && y == z) || indepRange(x, y, z)) Pidx[(x * n + y) * n + z] = m++;
    Sz.assign(n, {});
    for (int z = 0; z < n; z++) { Sz[z].push_back(z); for (int y = 0; y < n; y++) if (y != z && !adj[z][y]) Sz[z].push_back(y); }
    printf("graph=%s n=%d p=%d |Aut|=%zu |P|=%d type=(%d,%d,%d) variant=%s\n", g.c_str(), n, p, autos.size(), m, r1, r2, r3, variant.c_str());
    fflush(stdout);

    long long inst = 0, feas = 0; vector<string> wit;
    auto t0 = chrono::steady_clock::now();
    if (r3 == 0 && variant != "full" && variant != "B") {
        vector<Basis> L1, L2; enumRREF(r1, false, L1); enumRREF(r2, true, L2);
        if (r2 == 1) {  // Aut-reduce U2 (0/1 vectors)
            set<vector<int>> seen; vector<Basis> red;
            for (auto& B : L2) {
                vector<int> best = B[0];
                for (auto& a : autos) best = min(best, permVec(B[0], a));
                if (seen.insert(best).second) red.push_back(Basis{best});
            }
            L2 = red;
        }
        printf("|U1 list|=%zu |U2 list|=%zu\n", L1.size(), L2.size()); fflush(stdout);
        #pragma omp parallel for schedule(dynamic, 64) reduction(+:inst,feas)
        for (long long i = 0; i < (long long)L1.size(); i++) {
            for (auto& B2 : L2) {
                inst++;
                if (twoTypeOK(L1[i], B2)) {
                    feas++;
                    #pragma omp critical
                    { if ((int)wit.size() < maxprint) wit.push_back("U1=" + basisStr(L1[i]) + " U2=" + basisStr(B2)); }
                }
            }
        }
    } else if (r3 == 0 && variant == "B") {
        // U1 dim 1 full, Aut-reduced projective points; U2 normalised dim r2
        vector<Basis> L1, L2; enumRREF(r1, false, L1); enumRREF(r2, true, L2);
        if (r1 == 1) {
            set<vector<int>> seen; vector<Basis> red;
            for (auto& B : L1) {
                vector<int> best = projNorm(B[0]);
                for (auto& a : autos) best = min(best, projNorm(permVec(B[0], a)));
                if (seen.insert(best).second) red.push_back(Basis{best});
            }
            L1 = red;
        }
        printf("|U1 list|=%zu |U2 list|=%zu\n", L1.size(), L2.size()); fflush(stdout);
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:inst,feas)
        for (long long i = 0; i < (long long)L1.size(); i++) {
            for (auto& B2 : L2) {
                inst++;
                if (twoTypeOK(L1[i], B2)) {
                    feas++;
                    #pragma omp critical
                    { if ((int)wit.size() < maxprint) wit.push_back("U1=" + basisStr(L1[i]) + " U2=" + basisStr(B2)); }
                }
            }
        }
    } else {
        // general / three-type with full elimination
        vector<Basis> L1, L2, L3; enumRREF(r1, false, L1); enumRREF(r2, true, L2); enumRREF(r3, true, L3);
        vector<pair<Basis,Basis>> pairs;
        if (r2 <= 1 && r3 <= 1 && variant != "full") {
            set<pair<vector<int>,vector<int>>> seen;
            for (auto& B2 : L2) for (auto& B3 : L3) {
                vector<int> v2 = r2 ? B2[0] : vector<int>(n, 0), v3 = r3 ? B3[0] : vector<int>(n, 0);
                pair<vector<int>,vector<int>> best = {v2, v3};
                for (auto& a : autos) {
                    auto w2 = permVec(v2, a), w3 = permVec(v3, a);
                    best = min(best, make_pair(w2, w3));
                    if (r2 == r3) best = min(best, make_pair(w3, w2));
                }
                if (seen.insert(best).second) pairs.push_back({B2, B3});
            }
        } else {
            for (auto& B2 : L2) for (auto& B3 : L3) pairs.push_back({B2, B3});
        }
        printf("|U1 list|=%zu |(U2,U3) list|=%zu\n", L1.size(), pairs.size()); fflush(stdout);
        #pragma omp parallel for schedule(dynamic, 16) reduction(+:inst,feas)
        for (long long i = 0; i < (long long)L1.size(); i++) {
            for (auto& pr : pairs) {
                inst++;
                // cheap necessary filter: every vertex covered by some support (else delta_{uuu} certificate)
                bool cov = true;
                for (int u = 0; u < n && cov; u++) {
                    bool c = false;
                    for (auto& v : L1[i]) if (v[u]) c = true;
                    for (auto& v : pr.first) if (v[u]) c = true;
                    for (auto& v : pr.second) if (v[u]) c = true;
                    if (!c) cov = false;
                }
                if (!cov) continue;
                if (fullOK(L1[i], pr.first, pr.second)) {
                    feas++;
                    #pragma omp critical
                    { if ((int)wit.size() < maxprint) wit.push_back("U1=" + basisStr(L1[i]) + " U2=" + basisStr(pr.first) + " U3=" + basisStr(pr.second)); }
                }
            }
        }
    }
    double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    printf("instances=%lld feasible=%lld time=%.1fs\n", inst, feas, sec);
    for (auto& w : wit) printf("WITNESS %s\n", w.c_str());
    return 0;
}
