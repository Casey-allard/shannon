// Track C - Attack 2 (Part D):
// 1. Evaluates exact discrete B_0(Y_6) & 2-frame union & continuous MIS on our brand-new
//    strongly-coupled non-negacyclic crystals Y_1210 (r_min=1.909, deg=16) and Y_1215 (deg=4)!
// 2. Runs a focused 12s 4-thread SA hunting for:
//      (A) Maximum |det_Z(Y_6)| with EXACT r_min >= 2.0 (deg(<2) == 0 -> instant continuous lattice code in C_7^6!)
//      (B) Highest r_min / lowest deg(<2) at |det_Z(Y_6)| >= 1198 (strictly > C23 threshold!)
//    and tests BOTH continuous lattice MIS and discrete Dual-Bohr B_0(Y_6) on the best hits!

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <omp.h>
#include <random>
#include <vector>

using namespace std;

static constexpr int N6 = 117649;
static constexpr int DEG6 = 728;
static int8_t COORD[N6][6];
static int8_t OFF6[DEG6][6];
static int8_t MOD7[21];

static void init_tables() {
    for (int i = 0; i < 21; ++i) MOD7[i] = (i % 7 + 7) % 7;
    for (int v = 0; v < N6; ++v) {
        int t = v;
        for (int j = 0; j < 6; ++j) { COORD[v][j] = t % 7; t /= 7; }
    }
    int oi = 0;
    for (int d0 = -1; d0 <= 1; ++d0)
    for (int d1 = -1; d1 <= 1; ++d1)
    for (int d2 = -1; d2 <= 1; ++d2)
    for (int d3 = -1; d3 <= 1; ++d3)
    for (int d4 = -1; d4 <= 1; ++d4)
    for (int d5 = -1; d5 <= 1; ++d5) {
        if (!d0 && !d1 && !d2 && !d3 && !d4 && !d5) continue;
        OFF6[oi][0]=d0; OFF6[oi][1]=d1; OFF6[oi][2]=d2;
        OFF6[oi][3]=d3; OFF6[oi][4]=d4; OFF6[oi][5]=d5;
        ++oi;
    }
}

static int64_t det6_int(const int a[6][6]) {
    int64_t m[6][6];
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) m[i][j] = a[i][j];
    int sign = 1; int64_t prev_piv = 1;
    for (int k = 0; k < 6; ++k) {
        if (m[k][k] == 0) {
            int sw = -1;
            for (int r = k + 1; r < 6; ++r) if (m[r][k] != 0) { sw = r; break; }
            if (sw < 0) return 0;
            for (int c = 0; c < 6; ++c) swap(m[k][c], m[sw][c]);
            sign = -sign;
        }
        int64_t piv = m[k][k];
        for (int i = k + 1; i < 6; ++i) {
            for (int j = k + 1; j < 6; ++j)
                m[i][j] = (m[i][j] * piv - m[i][k] * m[k][j]) / prev_piv;
            m[i][k] = 0;
        }
        prev_piv = piv;
    }
    return sign * m[5][5];
}

static bool inv6_double(const int a[6][6], double inv[6][6]) {
    double aug[6][12];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) { aug[i][j] = (double)a[i][j]; aug[i][6+j] = (i==j)?1.0:0.0; }
    for (int col = 0; col < 6; ++col) {
        int piv = col; double mx = fabs(aug[col][col]);
        for (int r = col + 1; r < 6; ++r) if (fabs(aug[r][col]) > mx) { mx = fabs(aug[r][col]); piv = r; }
        if (mx < 1e-12) return false;
        if (piv != col) for (int j = 0; j < 12; ++j) swap(aug[col][j], aug[piv][j]);
        double d = aug[col][col];
        for (int j = 0; j < 12; ++j) aug[col][j] /= d;
        for (int r = 0; r < 6; ++r) {
            if (r == col) continue;
            double f = aug[r][col]; if (fabs(f) < 1e-15) continue;
            for (int j = 0; j < 12; ++j) aug[r][j] -= f * aug[col][j];
        }
    }
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) inv[i][j] = aug[i][6+j];
    return true;
}

static bool eval_lattice_6d(const int Y[6][6], int64_t &adet_out, double &rmin_out, int &deg_out, int64_t min_det=1020, int64_t max_det=1600) {
    int64_t det = det6_int(Y);
    adet_out = llabs(det);
    if (adet_out < min_det || adet_out > max_det) return false;

    __int128 H[6][6];
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) H[i][j] = Y[j][i];
    for (int col = 0; col < 6; ++col) {
        while (true) {
            int piv = -1; __int128 best = 0;
            for (int r = col; r < 6; ++r) {
                __int128 av = H[r][col] < 0 ? -H[r][col] : H[r][col];
                if (av > 0 && (piv < 0 || av < best)) { best = av; piv = r; }
            }
            if (piv < 0) return false;
            if (piv != col) for (int c = 0; c < 6; ++c) swap(H[col][c], H[piv][c]);
            if (H[col][col] < 0) for (int c = 0; c < 6; ++c) H[col][c] = -H[col][c];
            bool changed = false;
            for (int r = col + 1; r < 6; ++r) {
                if (H[r][col] != 0) {
                    __int128 q = H[r][col] / H[col][col];
                    if (H[r][col] < 0 && H[r][col] % H[col][col] != 0) q -= 1;
                    for (int c = 0; c < 6; ++c) H[r][c] -= q * H[col][c];
                    changed = true;
                }
            }
            if (!changed) break;
        }
        for (int r = 0; r < col; ++r) {
            __int128 q = H[r][col] / H[col][col];
            if (H[r][col] < 0 && H[r][col] % H[col][col] != 0) q -= 1;
            for (int c = 0; c < 6; ++c) H[r][c] -= q * H[col][c];
        }
    }
    int diag[6]; int64_t p = 1;
    for (int i = 0; i < 6; ++i) {
        if (H[i][i] <= 0 || H[i][i] > 2000) return false;
        diag[i] = (int)H[i][i]; p *= diag[i];
    }
    if (p != adet_out) return false;

    double Yinv[6][6]; if (!inv6_double(Y, Yinv)) return false;
    double B[6][6];
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) B[i][j] = 7.0 * Yinv[i][j];

    double rmin = 7.0; int deg = 0;
    for (int k0 = 0; k0 < diag[0]; ++k0)
    for (int k1 = 0; k1 < diag[1]; ++k1)
    for (int k2 = 0; k2 < diag[2]; ++k2)
    for (int k3 = 0; k3 < diag[3]; ++k3)
    for (int k4 = 0; k4 < diag[4]; ++k4)
    for (int k5 = 0; k5 < diag[5]; ++k5) {
        if (!k0 && !k1 && !k2 && !k3 && !k4 && !k5) continue;
        double mx = 0.0;
        for (int i = 0; i < 6; ++i) {
            double x = B[i][0]*k0 + B[i][1]*k1 + B[i][2]*k2 + B[i][3]*k3 + B[i][4]*k4 + B[i][5]*k5;
            x = fmod(x, 7.0); if (x < 0.0) x += 7.0;
            double d = (x <= 3.5) ? x : (7.0 - x);
            if (d > mx) mx = d;
        }
        if (mx < rmin) rmin = mx;
        if (mx < 2.0 - 1e-8) ++deg;
    }
    rmin_out = rmin; deg_out = deg;
    return true;
}

// Evaluate discrete B_0(Y) MIS quickly (2.5s, 4T)!
static int eval_discrete_box_mis(const int Y[6][6], double sec, int &n_box_out, double &avg_deg_out) {
    int M[6][6];
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) M[i][j] = ((Y[i][j] % 7) + 7) % 7;
    vector<int> verts; verts.reserve(16000);
    for (int v = 0; v < N6; ++v) {
        bool ok = true;
        for (int i = 0; i < 6; ++i) {
            int s = 0;
            for (int j = 0; j < 6; ++j) s += M[i][j] * COORD[v][j];
            int r = s % 7;
            if (r == 3 || r == 4) { ok = false; break; }
        }
        if (ok) verts.push_back(v);
    }
    int n = (int)verts.size();
    n_box_out = n;
    if (n == 0) { avg_deg_out = 0.0; return 0; }
    static int g2l[N6];
    memset(g2l, -1, sizeof(g2l));
    for (int i = 0; i < n; ++i) g2l[verts[i]] = i;

    vector<vector<int>> adj(n);
    long long tot_e = 0;
    #pragma omp parallel for reduction(+:tot_e) num_threads(4)
    for (int u = 0; u < n; ++u) {
        const int8_t *c = COORD[verts[u]];
        auto &au = adj[u]; au.reserve(100);
        for (int oi = 0; oi < DEG6; ++oi) {
            const int8_t *df = OFF6[oi];
            int nv = MOD7[c[0]+df[0]+7] + MOD7[c[1]+df[1]+7]*7 + MOD7[c[2]+df[2]+7]*49
                   + MOD7[c[3]+df[3]+7]*343 + MOD7[c[4]+df[4]+7]*2401 + MOD7[c[5]+df[5]+7]*16807;
            int lu = g2l[nv];
            if (lu >= 0) au.push_back(lu);
        }
        sort(au.begin(), au.end());
        tot_e += (long long)au.size();
    }
    avg_deg_out = (double)tot_e / (double)n;

    int best_sz = 0;
    auto t0 = chrono::steady_clock::now();
    #pragma omp parallel num_threads(4)
    {
        mt19937_64 rng(54321ULL + 997ULL * omp_get_thread_num());
        vector<uint8_t> in_s(n, 0);
        vector<int16_t> conf(n, 0);
        vector<int> owner_sum(n, 0);
        vector<int> cur, free_l, tight_l;
        vector<int> pos_c(n,-1), pos_f(n,-1), pos_t(n,-1), tabu(n,0);
        vector<vector<int>> bkt(n);
        auto f_add = [&](int u){ if (pos_f[u]<0){ pos_f[u]=free_l.size(); free_l.push_back(u);} };
        auto f_rem = [&](int u){ int p=pos_f[u]; if(p>=0){ int l=free_l.back(); free_l[p]=l; pos_f[l]=p; free_l.pop_back(); pos_f[u]=-1;} };
        auto t_add = [&](int u){ if (pos_t[u]<0){ pos_t[u]=tight_l.size(); tight_l.push_back(u);} };
        auto t_rem = [&](int u){ int p=pos_t[u]; if(p>=0){ int l=tight_l.back(); tight_l[p]=l; pos_t[l]=p; tight_l.pop_back(); pos_t[u]=-1;} };
        auto add_v = [&](int u){
            in_s[u]=1; pos_c[u]=cur.size(); cur.push_back(u); f_rem(u); t_rem(u);
            for (int w : adj[u]) { int c=++conf[w]; owner_sum[w]+=u; if(!in_s[w]){ if(c==1){f_rem(w);t_add(w);} else if(c==2) t_rem(w);} }
        };
        auto rem_v = [&](int u){
            in_s[u]=0; int p=pos_c[u], l=cur.back(); cur[p]=l; pos_c[l]=p; cur.pop_back(); pos_c[u]=-1;
            if(conf[u]==0) f_add(u); else if(conf[u]==1) t_add(u);
            for (int w : adj[u]) { int c=--conf[w]; owner_sum[w]-=u; if(!in_s[w]){ if(c==0){t_rem(w);f_add(w);} else if(c==1) t_add(w);} }
        };
        int lb = 0;
        while (chrono::duration<double>(chrono::steady_clock::now() - t0).count() < sec) {
            fill(in_s.begin(),in_s.end(),0); fill(conf.begin(),conf.end(),0); fill(owner_sum.begin(),owner_sum.end(),0);
            fill(pos_c.begin(),pos_c.end(),-1); fill(pos_f.begin(),pos_f.end(),-1); fill(pos_t.begin(),pos_t.end(),-1);
            fill(tabu.begin(),tabu.end(),0); cur.clear(); free_l.clear(); tight_l.clear();
            for (int u=0; u<n; ++u) f_add(u);
            while (!free_l.empty()) {
                int bu = free_l[rng()%free_l.size()];
                for (int k=0; k<2; ++k) { int c = free_l[rng()%free_l.size()]; if (adj[c].size() < adj[bu].size()) bu = c; }
                add_v(bu);
            }
            if ((int)cur.size() > lb) lb = (int)cur.size();
            int no_imp = 0;
            for (int step = 1; step <= 40000; ++step) {
                if ((step & 1023) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= sec) break;
                if (!free_l.empty()) {
                    while (!free_l.empty()) add_v(free_l[rng()%free_l.size()]);
                    if ((int)cur.size() > lb) { lb = (int)cur.size(); no_imp = 0; }
                    continue;
                }
                vector<int> touched;
                for (int u : tight_l) { int v = owner_sum[u]; if (bkt[v].empty()) touched.push_back(v); bkt[v].push_back(u); }
                bool did12 = false;
                if (!touched.empty()) {
                    int s0 = rng()%touched.size();
                    for (size_t k=0; k<touched.size() && !did12; ++k) {
                        int v = touched[(s0+k)%touched.size()];
                        auto &bv = bkt[v];
                        for (size_t i=0; i<bv.size() && !did12; ++i)
                            for (size_t j=i+1; j<bv.size(); ++j)
                                if (!binary_search(adj[bv[i]].begin(), adj[bv[i]].end(), bv[j])) {
                                    rem_v(v); add_v(bv[i]); add_v(bv[j]); did12 = true; break;
                                }
                    }
                }
                for (int v : touched) bkt[v].clear();
                if (did12) { if ((int)cur.size() > lb) { lb = (int)cur.size(); no_imp = 0; } continue; }
                int cu = -1;
                if (!tight_l.empty()) {
                    for (int t=0; t<16; ++t) { int u = tight_l[rng()%tight_l.size()]; if (tabu[u] <= step) { cu = u; break; } }
                }
                if (cu >= 0) { int v = owner_sum[cu]; rem_v(v); add_v(cu); tabu[v] = step + 7 + (rng()%9); }
                else { for (int kk=0; kk<2 && !cur.empty(); ++kk) { int v = cur[rng()%cur.size()]; rem_v(v); tabu[v] = step + 9; } }
                if (++no_imp > 10000) break;
            }
        }
        #pragma omp critical
        { if (lb > best_sz) best_sz = lb; }
    }
    return best_sz;
}

int main() {
    init_tables();
    auto t0 = chrono::steady_clock::now();

    // 1. Hunt for MAX |det_Z(Y_6)| with EXACT r_min >= 2.0 (deg == 0 -> instant zero-conflict 6D lattice packing!)
    int best_zero_det = 0;
    double best_zero_rmin = 0.0;
    int best_zero_Y[6][6] = {};

    int best_1200_deg = 9999;
    double best_1200_rmin = 0.0;
    int64_t best_1200_det = 0;
    int best_1200_Y[6][6] = {};

    // Start with Y_1210 and Y_1215 we just discovered!
    int Y1210[6][6] = {
        { 3,  0,  0,  0,  0,  1},
        { 0, -3, -1,  0,  1,  0},
        { 1,  2, -3,  0,  0,  2},
        { 3,  0,  0,  3,  2, -1},
        { 3, -2,  3,  1, -3,  1},
        {-1, -3, -1,  0,  1,  3}
    };
    int Y1215[6][6] = {
        {-3, -3, -2, -3,  2, -2},
        { 0, -3,  0,  0,  3,  0},
        { 2, -3, -3, -3,  1,  0},
        { 2,  1,  0, -3,  1, -3},
        { 0,  0,  1,  0, -3,  0},
        { 0,  1,  0,  0,  3, -3}
    };
    int nbox; double adeg;
    int mis1210 = eval_discrete_box_mis(Y1210, 2.5, nbox, adeg);
    printf("Y_1210 (rmin=1.909, deg=16): discrete B_0 |V|=%d avgDeg=%.2f -> MIS=%d (rate=%.5f)\n", nbox, adeg, mis1210, pow((double)mis1210, 1.0/6.0));
    int mis1215 = eval_discrete_box_mis(Y1215, 2.5, nbox, adeg);
    printf("Y_1215 (rmin=1.400, deg= 4): discrete B_0 |V|=%d avgDeg=%.2f -> MIS=%d (rate=%.5f)\n", nbox, adeg, mis1215, pow((double)mis1215, 1.0/6.0));
    fflush(stdout);

    // 2. Run 8s 4-thread hunt for EXACT deg(<2)==0 max |det| AND best |det|>=1198 crystal!
    auto t1 = chrono::steady_clock::now();
    long long evals = 0;
    #pragma omp parallel num_threads(4) reduction(+:evals)
    {
        mt19937_64 rng(314159ULL + 1009ULL * omp_get_thread_num());
        uniform_real_distribution<double> U01(0.0, 1.0);
        for (int traj = 0; traj < 800; ++traj) {
            if (chrono::duration<double>(chrono::steady_clock::now() - t1).count() > 8.0) break;
            int Y[6][6] = {};
            if (traj % 3 == 0) {
                memcpy(Y, Y1215, sizeof(Y));
            } else if (traj % 3 == 1) {
                memcpy(Y, Y1210, sizeof(Y));
            } else {
                // Y2(10) x 3 (det=1000, deg=0, r_min=2.100!) perturbed to climb det > 1000 while keeping deg==0!
                int y2[2][2] = {{3, 1}, {-1, 3}};
                for (int b = 0; b < 3; ++b)
                    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) Y[2*b+i][2*b+j] = y2[i][j];
                // Add random coupling
                Y[rng()%6][rng()%6] = (rng()%2) ? 1 : -1;
            }
            int64_t det = 0; double rm = 0.0; int dg = 9999;
            bool ok = eval_lattice_6d(Y, det, rm, dg, 1000, 1500);
            ++evals;
            auto sc_fn = [&](int64_t d, double r, int g) -> double {
                if (traj % 2 == 0) {
                    // Mode A: Hunt MAX det with deg == 0!
                    return (double)d * 0.04 - 2.5 * g + (r >= 2.0 - 1e-8 ? 15.0 : r * 3.0);
                } else {
                    // Mode B: Hunt det >= 1198 with MIN deg and MAX r_min!
                    double pdet = (d < 1198) ? -0.15 * (1198 - d) : 0.005 * (d - 1198);
                    return pdet - 0.8 * g + 8.0 * r;
                }
            };
            double cur = ok ? sc_fn(det, rm, dg) : -500.0;
            for (int step = 0; step < 500; ++step) {
                double temp = 2.0 * pow(0.02 / 2.0, (double)step / 500.0);
                int r1 = rng() % 6, c1 = rng() % 6, o1 = Y[r1][c1];
                int n1 = (int)(rng() % 7) - 3;
                if (n1 == o1) continue;
                Y[r1][c1] = n1;
                int64_t d2 = 0; double r2 = 0.0; int g2 = 9999;
                bool ok2 = eval_lattice_6d(Y, d2, r2, g2, 1000, 1500);
                ++evals;
                if (!ok2) { Y[r1][c1] = o1; continue; }
                double s2 = sc_fn(d2, r2, g2);
                if (s2 > cur || U01(rng) < exp((s2 - cur) / temp)) {
                    cur = s2;
                    #pragma omp critical
                    {
                        if (g2 == 0 && d2 > best_zero_det) {
                            best_zero_det = (int)d2; best_zero_rmin = r2;
                            memcpy(best_zero_Y, Y, sizeof(Y));
                        }
                        if (d2 >= 1198 && (g2 < best_1200_deg || (g2 == best_1200_deg && r2 > best_1200_rmin))) {
                            best_1200_deg = g2; best_1200_rmin = r2; best_1200_det = d2;
                            memcpy(best_1200_Y, Y, sizeof(Y));
                        }
                    }
                } else {
                    Y[r1][c1] = o1;
                }
            }
        }
    }
    printf("\nHunt complete (%lld HNF evals in %.2fs):\n", evals, chrono::duration<double>(chrono::steady_clock::now()-t1).count());
    printf("  MAX ZERO-CONFLICT (deg=0, r_min>=2.0) 6D Lattice: |detZ|=%d (rate=%.5f), r_min=%.6f\n",
           best_zero_det, best_zero_det > 0 ? pow((double)best_zero_det, 1.0/6.0) : 0.0, best_zero_rmin);
    if (best_zero_det > 0) {
        for (int i = 0; i < 6; ++i)
            printf("    [%2d,%2d,%2d,%2d,%2d,%2d]\n", best_zero_Y[i][0],best_zero_Y[i][1],best_zero_Y[i][2],best_zero_Y[i][3],best_zero_Y[i][4],best_zero_Y[i][5]);
    }
    printf("  MIN-DEG (>=1198) 6D Lattice: |detZ|=%lld, deg(<2)=%d, r_min=%.6f\n",
           (long long)best_1200_det, best_1200_deg, best_1200_rmin);
    if (best_1200_det >= 1198) {
        for (int i = 0; i < 6; ++i)
            printf("    [%2d,%2d,%2d,%2d,%2d,%2d]\n", best_1200_Y[i][0],best_1200_Y[i][1],best_1200_Y[i][2],best_1200_Y[i][3],best_1200_Y[i][4],best_1200_Y[i][5]);
        int mis_b = eval_discrete_box_mis(best_1200_Y, 2.5, nbox, adeg);
        printf("    -> discrete B_0 |V|=%d avgDeg=%.2f -> MIS=%d (rate=%.5f)\n", nbox, adeg, mis_b, pow((double)mis_b, 1.0/6.0));
    }
    return 0;
}
