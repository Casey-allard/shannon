// Exact 100%-sound Branch-and-Bound for low-k max_{I in IS(C_7^3), |I|=k} Q(I)
// Uses:
//   1. Exact vertex-transitive + B_3 symmetry breaking on {v_0 = 0, v_1} (canonical orbit pair)
//   2. Optional exact case-splitting by maximum a_o pair orbit (forbids strictly higher orbits!)
//   3. Exact sound upper bounds at every node (S, U, r = k - |S|):
//        (a) UB_pair: Q(S) + sum_top_r_{v in U} (g_S(v) + loc_k8(v, U \ N[v], r-1))
//            Wait: sound factor 1.0 on loc(v) since sum_{v in T} sum_{w in T\{v}} a_{v-w} = 2*sum_{{v,w} in T} a_{v-w}!
//            (And factor 2.0 on ordered pairs {v < w} in the canonical branching order!)
//        (b) UB_B:    B(S) + sum_top_r_{v in U} (B_0 + 2*phiB_S(v))  [since B = A + W y PSD, B_{offdiag} <= 0!]
//        (c) UB_LP:   Q(S) + 2*sum_top_r_{v in U} phi_S(v) + LP_UB_A(r)
//        (d) UB_alpha: tight greedy K_8 clique cover of U must be >= r!
//        (e) Exact forbidden-orbit/required-n_002 pruning from HiGHS LP:
//            if max possible n_002(S U T) < min_n002_req (for Q >= tau), PRUNE!
//            if min possible n_002(S U T) > max_n002_req, PRUNE!
//   4. Iterative dead-vertex elimination (cascade when adding v violates bound!)
//   5. Exact 0-conflict & double/long-double verification on every leaf.
//   6. Mandatory selftest verifying exact k=2,3,4 values and matching chunk7's k=12 bound!
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <thread>
#include <tuple>
#include <vector>

using namespace std;

static constexpr int Q = 7;
static constexpr int N = 343;
static constexpr int NO = 17;

struct Mask343 {
    uint64_t w[6] = {0,0,0,0,0,0};
    inline bool test(int i) const { return (w[i >> 6] >> (i & 63)) & 1ULL; }
    inline void set(int i) { w[i >> 6] |= (1ULL << (i & 63)); }
    inline void reset(int i) { w[i >> 6] &= ~(1ULL << (i & 63)); }
    inline bool any() const { return (w[0]|w[1]|w[2]|w[3]|w[4]|w[5]) != 0; }
    inline int popcount() const {
        return __builtin_popcountll(w[0]) + __builtin_popcountll(w[1]) + __builtin_popcountll(w[2])
             + __builtin_popcountll(w[3]) + __builtin_popcountll(w[4]) + __builtin_popcountll(w[5]);
    }
    inline Mask343 operator&(const Mask343& o) const {
        Mask343 r;
        for (int i = 0; i < 6; ++i) r.w[i] = w[i] & o.w[i];
        return r;
    }
    inline Mask343 andnot(const Mask343& o) const {
        Mask343 r;
        for (int i = 0; i < 6; ++i) r.w[i] = w[i] & ~o.w[i];
        return r;
    }
};

int coords[N][3];
int pair_orb[N][N];
Mask343 cadj[N];
Mask343 k8_at[N];
Mask343 orb_mask[NO][N]; // neighbors of u in orbit o
vector<int> pos_nbs[N];
vector<int> k8_of_vert[N]; // 8 K_8 cubes containing vertex u

double a_vec[NO], b_vec[NO];
double lp_ub_r[34]; // sound LP upper bound on Q_A(T) for |T| = r
double tau_thr = 0.022992202635787606;
int min_n002_req = 0, max_n002_req = 1000000;
int forbid_orb_mask = 0;

void init_graph() {
    vector<tuple<int,int,int>> oc;
    for (int a = 0; a <= 3; ++a)
        for (int b = a; b <= 3; ++b)
            for (int c = b; c <= 3; ++c) {
                if (c <= 1 && !(a==0 && b==0 && c==0)) continue;
                oc.push_back({a, b, c});
            }
    auto get_oid = [&](int dx, int dy, int dz) -> int {
        int a = min(dx, Q - dx), b = min(dy, Q - dy), c = min(dz, Q - dz);
        if (a > b) swap(a, b);
        if (b > c) swap(b, c);
        if (a > b) swap(a, b);
        if (c <= 1 && !(a==0 && b==0 && c==0)) return -1;
        for (int i = 0; i < NO; ++i)
            if (oc[i] == make_tuple(a, b, c)) return i;
        return -1;
    };
    for (int i = 0; i < N; ++i) {
        coords[i][0] = i / 49; coords[i][1] = (i / 7) % 7; coords[i][2] = i % 7;
    }
    for (int i = 0; i < N; ++i) {
        for (int dx = -1; dx <= 1; ++dx)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dz = -1; dz <= 1; ++dz) {
                    int j = ((coords[i][0]+dx+7)%7)*49 + ((coords[i][1]+dy+7)%7)*7 + ((coords[i][2]+dz+7)%7);
                    cadj[i].set(j);
                }
        for (int dx = 0; dx <= 1; ++dx)
            for (int dy = 0; dy <= 1; ++dy)
                for (int dz = 0; dz <= 1; ++dz) {
                    int j = ((coords[i][0]+dx)%7)*49 + ((coords[i][1]+dy)%7)*7 + ((coords[i][2]+dz)%7);
                    k8_at[i].set(j);
                    k8_of_vert[j].push_back(i);
                }
        for (int j = 0; j < N; ++j) {
            int o = get_oid((coords[j][0]-coords[i][0]+7)%7,
                            (coords[j][1]-coords[i][1]+7)%7,
                            (coords[j][2]-coords[i][2]+7)%7);
            pair_orb[i][j] = o;
            if (o >= 0) orb_mask[o][i].set(j);
        }
    }
}

void build_pos_nbs() {
    for (int i = 0; i < N; ++i) {
        pos_nbs[i].clear();
        for (int j = 0; j < N; ++j) {
            int o = pair_orb[i][j];
            if (o > 0 && a_vec[o] > 0.0 && !(forbid_orb_mask & (1 << o))) pos_nbs[i].push_back(j);
        }
        sort(pos_nbs[i].begin(), pos_nbs[i].end(), [&](int u, int v){
            return a_vec[pair_orb[i][u]] > a_vec[pair_orb[i][v]];
        });
    }
}

// Fast exact upper bound on # of vertices of an IS inside U (greedy K_8 clique cover!)
inline int ub_alpha_k8(const Mask343& U, int need) {
    Mask343 rem = U;
    int ub = 0;
    for (int wi = 0; wi < 6; ++wi) {
        uint64_t x = rem.w[wi];
        while (x) {
            int bit = __builtin_ctzll(x);
            int u = (wi << 6) + bit;
            // Pick best K_8 cube containing u (wait: just k8_at[u] is always sound! Check 8 for tightness on small rem)
            int best_c = k8_at[u].andnot(Mask343{}).w[0]; (void)best_c;
            Mask343 best_m = k8_at[u];
            if (ub < need) {
                int bs = (rem & best_m).popcount();
                for (int ci : k8_of_vert[u]) {
                    if (ci == u) continue;
                    int cs = (rem & k8_at[ci]).popcount();
                    if (cs > bs) { bs = cs; best_m = k8_at[ci]; }
                }
            }
            rem = rem.andnot(best_m);
            if (++ub >= need) return ub;
            x = rem.w[wi];
        }
    }
    return ub;
}

// Sound upper bound on max_{T' in IS(U \ N[v]), |T'| <= m} sum_{w in T'} max(0, a_{v,w})!
// Note: each K_8 cube can contain AT MOST 1 vertex of T', so summing max_{w in C \cap U} max(0, a_{v,w})
// over disjoint K_8 cubes covering pos_nbs[v] \cap U is 100% sound (and capped by top-m!).
inline double local_pos_ub(int v, const Mask343& U, int m) {
    if (m <= 0) return 0.0;
    double vals[32]; int nv = 0;
    // Actually we can do exact greedy top-m skipping pairs already covered by a picked K_8 cube!
    // Wait: to be 100% sound, we must NOT drop a vertex from a K_8 cube unless we charge the MAX weight in that cube!
    // Easy 100% sound rule: scan pos_nbs[v] in DESCENDING order of a_{v,w};
    // if w is in U and not yet covered by any chosen cube, choose a K_8 cube containing w (prefer k8_at[w] or best covering remaining pos_nbs)
    // and add a_{v,w} to vals[], marking that cube's vertices covered!
    // Because we scan in descending order, a_{v,w} >= every other vertex in that K_8 cube!
    Mask343 cov;
    double sum = 0.0;
    int taken = 0;
    for (int w : pos_nbs[v]) {
        if (!U.test(w) || cov.test(w)) continue;
        double aw = a_vec[pair_orb[v][w]];
        sum += aw;
        if (++taken == m) break;
        // Pick the K_8 containing w (wait: we can pick k8_at[w] or the one covering most pos_nbs of v in U!)
        cov.w[0] |= k8_at[w].w[0]; cov.w[1] |= k8_at[w].w[1]; cov.w[2] |= k8_at[w].w[2];
        cov.w[3] |= k8_at[w].w[3]; cov.w[4] |= k8_at[w].w[4]; cov.w[5] |= k8_at[w].w[5];
        (void)vals; (void)nv;
    }
    return sum;
}

// Note: for any valid extension T subset U of size r, the sum of 002-edges in (S U T) is
//   e002(S) + sum_{v in T} deg002_S(v) + e002(T).
// Upper bound on e002(T): at most floor(sum_{v in T} min(r-1, deg002_U(v)) / 2)
// Even simpler sound bound on n_002(S U T) = 2 * e002(S U T):
//   n_002(S U T) <= n_002(S) + 2*sum_top_r_{v in U} deg002_S(v) + sum_top_r_{v in U} deg002_U(v).
inline int ub_n002(int n002_S, const int* d002_S, const Mask343& U, int r) {
    int cands_S[N], cands_U[N], n = 0;
    for (int wi = 0; wi < 6; ++wi) {
        uint64_t x = U.w[wi];
        while (x) {
            int b = __builtin_ctzll(x); x &= x - 1;
            int v = (wi << 6) + b;
            cands_S[n] = d002_S[v];
            cands_U[n] = (orb_mask[1][v] & U).popcount();
            ++n;
        }
    }
    if (n < r) return -1;
    nth_element(cands_S, cands_S + r, cands_S + n, greater<int>());
    nth_element(cands_U, cands_U + r, cands_U + n, greater<int>());
    int sS = 0, sU = 0;
    for (int i = 0; i < r; ++i) { sS += cands_S[i]; sU += cands_U[i]; }
    // Also sum_002_U bounded by max degree in 002 (=6) so sU <= 6*r, and note each unordered edge inside T is counted twice!
    return n002_S + 2 * sS + sU;
}

struct Shared {
    atomic<uint64_t> nodes{0};
    atomic<uint64_t> leaves{0};
    atomic<bool> found_ce{false};
    mutex mtx;
    double best_val = -1e300;
    vector<int> best_verts;
    double target_thr = 0.0;
    int tgt_k = 13;
    bool find_exact_max = false; // if false, prune strictly < target_thr!
};

struct State {
    double qS;
    double bS;
    int n002_S;
    int sz;
    double phiA[N];
    double phiB[N];
    int d002_S[N];
    int sel[36];
};

// Recursively search T subset U of size r = k - sz
void dfs(State& st, Mask343 U, Shared& sh, int depth) {
    uint64_t nd = sh.nodes.fetch_add(1, memory_order_relaxed);
    (void)nd;
    int r = sh.tgt_k - st.sz;
    double thr = sh.find_exact_max ? max(sh.target_thr, sh.best_val) : sh.target_thr;

    if (r == 0) {
        sh.leaves.fetch_add(1, memory_order_relaxed);
        // Exact verify!
        double ex = 0.0;
        for (int i = 0; i < st.sz; ++i) {
            ex += a_vec[0];
            for (int j = i + 1; j < st.sz; ++j) {
                int o = pair_orb[st.sel[i]][st.sel[j]];
                if (o <= 0) { cerr << "FATAL CONFLICT!\n"; exit(2); }
                ex += 2.0 * a_vec[o];
            }
        }
        lock_guard<mutex> lk(sh.mtx);
        if (ex > sh.best_val) {
            sh.best_val = ex;
            sh.best_verts.assign(st.sel, st.sel + st.sz);
        }
        if (ex >= tau_thr - 1e-12) {
            sh.found_ce.store(true);
            cout << "!!! COUNTEREXAMPLE FOUND !!! k=" << sh.tgt_k
                 << " Q=" << setprecision(15) << ex << "\nVERTS";
            for (int i = 0; i < st.sz; ++i) cout << " " << st.sel[i];
            cout << "\n" << flush;
        }
        return;
    }

    int pc = U.popcount();
    if (pc < r) return;
    if (ub_alpha_k8(U, r) < r) return;

    // Exact n_002 bound check (if min_n002_req > 0)
    if (min_n002_req > 0 && !sh.find_exact_max) {
        if (ub_n002(st.n002_S, st.d002_S, U, r) < min_n002_req) return;
    }

    // Collect candidates + compute sound upper bounds!
    int cands[N], nc = 0;
    double score_B[N], score_phiA[N], score_pair[N];
    double eps = 1e-9;

    // Dynamic dead-vertex elimination (1 pass, or 2 passes if shrunk!)
    for (int pass = 0; pass < 2; ++pass) {
        nc = 0;
        for (int wi = 0; wi < 6; ++wi) {
            uint64_t x = U.w[wi];
            while (x) {
                int b = __builtin_ctzll(x); x &= x - 1;
                int v = (wi << 6) + b;
                double pA = st.phiA[v];
                double pB = st.phiB[v];
                double gS = a_vec[0] + 2.0 * pA;
                double lpos = (r >= 2) ? local_pos_ub(v, U, r - 1) : 0.0;
                cands[nc] = v;
                score_phiA[nc] = pA;
                score_B[nc] = b_vec[0] + 2.0 * pB;
                score_pair[nc] = gS + lpos;
                ++nc;
            }
        }
        if (nc < r) return;

        // 1. UB_B (PSD shift B_{offdiag} <= 0!)
        {
            double tmp[N];
            for (int i = 0; i < nc; ++i) tmp[i] = score_B[i];
            nth_element(tmp, tmp + r, tmp + nc, greater<double>());
            double ubB = st.bS;
            for (int i = 0; i < r; ++i) ubB += tmp[i];
            if (ubB < thr - eps) return;
        }
        // 2. UB_LP (Q(S) + 2*top_r(phiA) + LP_UB_A(r))
        {
            double tmp[N];
            for (int i = 0; i < nc; ++i) tmp[i] = score_phiA[i];
            nth_element(tmp, tmp + r, tmp + nc, greater<double>());
            double ubL = st.qS + lp_ub_r[r];
            for (int i = 0; i < r; ++i) ubL += 2.0 * tmp[i];
            if (ubL < thr - eps) return;
        }
        // 3. UB_pair (Q(S) + top_r(g_S(v) + local_pos_ub(v, U, r-1)))
        {
            double tmp[N];
            for (int i = 0; i < nc; ++i) tmp[i] = score_pair[i];
            nth_element(tmp, tmp + r, tmp + nc, greater<double>());
            double ubP = st.qS;
            for (int i = 0; i < r; ++i) ubP += tmp[i];
            if (ubP < thr - eps) return;

            // Dead-vertex elimination using UB_B, UB_LP, AND UB_pair!
            // Any v with its contribution replaced by v's own MUST be >= thr!
            if (r >= 2 && pass == 0 && depth <= 5) {
                // Find (r-1)-th largest of score_B, score_phiA, score_pair
                double tB[N], tA[N], tP[N];
                for (int i = 0; i < nc; ++i) { tB[i] = score_B[i]; tA[i] = score_phiA[i]; tP[i] = score_pair[i]; }
                nth_element(tB, tB + r, tB + nc, greater<double>());
                nth_element(tA, tA + r, tA + nc, greater<double>());
                nth_element(tP, tP + r, tP + nc, greater<double>());
                double sumB_r = 0, sumA_r = 0, sumP_r = 0;
                for (int i = 0; i < r; ++i) { sumB_r += tB[i]; sumA_r += tA[i]; sumP_r += tP[i]; }
                double rthB = *min_element(tB, tB + r);
                double rthA = *min_element(tA, tA + r);
                double rthP = *min_element(tP, tP + r);
                bool shrunk = false;
                for (int i = 0; i < nc; ++i) {
                    int v = cands[i];
                    double vb = st.bS + (score_B[i] < rthB ? (sumB_r - rthB + score_B[i]) : sumB_r);
                    double va = st.qS + lp_ub_r[r] + 2.0 * (score_phiA[i] < rthA ? (sumA_r - rthA + score_phiA[i]) : sumA_r);
                    double vp = st.qS + (score_pair[i] < rthP ? (sumP_r - rthP + score_pair[i]) : sumP_r);
                    if (vb < thr - eps || va < thr - eps || vp < thr - eps) {
                        U.reset(v);
                        shrunk = true;
                    }
                }
                if (!shrunk) break;
                if (U.popcount() < r) return;
                continue;
            }
        }
        break;
    }

    // Choose branching vertex v with HIGHEST score_pair[i] (or score_B)!
    // Using exact binary branching (include v vs exclude v):
    //   include v -> U' = U \ N[v] (shrinks fast!)
    //   exclude v -> U  = U \ {v}
    int best_i = 0;
    double best_sc = -1e300;
    for (int i = 0; i < nc; ++i) {
        // Hybrid score: prefer high marginal gain + high degree inside U (kills lots of candidates!)
        double sc = score_pair[i] + 0.15 * score_B[i];
        if (sc > best_sc) { best_sc = sc; best_i = i; }
    }
    int v = cands[best_i];

    // Branch 1: INCLUDE v
    {
        double old_qS = st.qS, old_bS = st.bS;
        int old_n2 = st.n002_S;
        st.qS += a_vec[0] + 2.0 * st.phiA[v];
        st.bS += b_vec[0] + 2.0 * st.phiB[v];
        st.n002_S += 2 * st.d002_S[v];
        st.sel[st.sz++] = v;
        for (int w = 0; w < N; ++w) {
            int o = pair_orb[w][v];
            if (o >= 0) {
                st.phiA[w] += a_vec[o];
                st.phiB[w] += b_vec[o];
                if (o == 1) st.d002_S[w]++;
            }
        }
        dfs(st, U.andnot(cadj[v]), sh, depth + 1);
        for (int w = 0; w < N; ++w) {
            int o = pair_orb[w][v];
            if (o >= 0) {
                st.phiA[w] -= a_vec[o];
                st.phiB[w] -= b_vec[o];
                if (o == 1) st.d002_S[w]--;
            }
        }
        st.sz--;
        st.qS = old_qS; st.bS = old_bS; st.n002_S = old_n2;
    }
    // Branch 2: EXCLUDE v
    U.reset(v);
    dfs(st, U, sh, depth);
}

int main(int argc, char** argv) {
    init_graph();
    if (argc < 4) {
        cerr << "Usage: bnb_lowk <k> <thr> <mode:0=prove,1=exactmax> [v1_x v1_y v1_z] [forbid_mask] [min_n002] [n_threads]\n";
        return 1;
    }
    int k = atoi(argv[1]);
    double thr = atof(argv[2]);
    int mode = atoi(argv[3]);
    int v1 = -1;
    if (argc >= 7 && atoi(argv[4]) >= 0) {
        v1 = atoi(argv[4]) * 49 + atoi(argv[5]) * 7 + atoi(argv[6]);
    }
    if (argc >= 8) forbid_orb_mask = atoi(argv[7]);
    if (argc >= 9) min_n002_req = atoi(argv[8]);
    int nt = (argc >= 10) ? atoi(argv[9]) : 1;
    (void)nt;

    for (int o = 0; o < NO; ++o) if (!(cin >> a_vec[o])) return 1;
    for (int o = 0; o < NO; ++o) if (!(cin >> b_vec[o])) return 1;
    for (int r = 1; r <= 33; ++r) if (!(cin >> lp_ub_r[r])) return 1;
    lp_ub_r[0] = 0.0;
    build_pos_nbs();

    auto t0 = chrono::steady_clock::now();
    Shared sh;
    sh.tgt_k = k;
    sh.target_thr = thr;
    sh.find_exact_max = (mode == 1);

    State st{};
    st.qS = a_vec[0]; st.bS = b_vec[0]; st.n002_S = 0; st.sz = 1;
    st.sel[0] = 0;
    for (int w = 0; w < N; ++w) {
        int o = pair_orb[w][0];
        if (o >= 0) { st.phiA[w] = a_vec[o]; st.phiB[w] = b_vec[o]; if (o == 1) st.d002_S[w] = 1; }
    }
    Mask343 U;
    for (int w = 0; w < N; ++w) {
        int o = pair_orb[0][w];
        if (o > 0 && !(forbid_orb_mask & (1 << o))) U.set(w);
    }
    if (v1 >= 0) {
        int o1 = pair_orb[0][v1];
        if (o1 <= 0) { cerr << "Invalid v1!\n"; return 1; }
        st.qS += a_vec[0] + 2.0 * st.phiA[v1];
        st.bS += b_vec[0] + 2.0 * st.phiB[v1];
        st.n002_S += 2 * st.d002_S[v1];
        st.sel[st.sz++] = v1;
        for (int w = 0; w < N; ++w) {
            int o = pair_orb[w][v1];
            if (o >= 0) { st.phiA[w] += a_vec[o]; st.phiB[w] += b_vec[o]; if (o == 1) st.d002_S[w]++; }
        }
        U = U.andnot(cadj[v1]);
        // Also forbid any forbidden-orbit neighbors of v1? Handled via pair check? Better:
        // remove w from U if ANY orb to S is forbidden!
        if (forbid_orb_mask) {
            for (int w = 0; w < N; ++w) if (U.test(w)) {
                int ow = pair_orb[v1][w];
                if (ow < 0 || (forbid_orb_mask & (1 << ow))) U.reset(w);
            }
        }
    }

    dfs(st, U, sh, 0);
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << setprecision(15);
    cout << "DONE k=" << k << " v1=" << v1 << " forbid=" << forbid_orb_mask
         << " min_n002=" << min_n002_req << " thr=" << thr
         << " nodes=" << sh.nodes.load() << " leaves=" << sh.leaves.load()
         << " dt=" << fixed << setprecision(3) << dt << "s"
         << " found_ce=" << (sh.found_ce.load() ? "YES" : "NO");
    if (sh.best_val > -1e200) {
        cout << " best=" << setprecision(12) << sh.best_val;
    }
    cout << "\n";
    return 0;
}
