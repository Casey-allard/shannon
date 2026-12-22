// order_eval.cpp -- fast exact R_phi (and optional R2) for coordinate
// permutations of a fixed signed kernel D on n=21 coordinates.
//
// Dsig: m x n uint8 digits in {0,1,2} (= signed digit {-1,0,+1} + 1).
// p:    m doubles, normalized weight law p_i = u1^{wt_i} / Z.
// target: precomputed sum_i p_i * wt_i * ln(1/u1).
// order: n int32 column indices (order[lev] is the coordinate read at level lev).
//
// Prefix-trie evaluation: at each level rows are grouped by parent prefix id;
// key = parent*3 + digit (counting sort), child masses aggregated, collision
// probability C = sum_child_mass^2 / parent_mass^2, contribution
// parent_mass * phi(C) with phi the exact two-valued extremizer (support m<=3
// on C in [1/3,1], identical to n21_lib.phi_fast).
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

static inline double phi_val(double C) {
    if (C >= 1.0 - 1e-15) return 0.0;
    if (C <= 1.0 / 3.0 + 1e-14) return std::log(3.0);
    double best = 1e300;
    for (int m = 2; m <= 3; ++m) {
        for (int k = 1; k < m; ++k) {
            double V = C - 1.0 / (double)m;
            if (V < -1e-13) continue;
            double Vp = V > 0.0 ? V : 0.0;
            double db = std::sqrt(Vp * (double)(m - k) / (double)(k * m));
            double da = std::sqrt(Vp * (double)k / (double)((m - k) * m));
            double b = 1.0 / (double)m + db;
            double a = 1.0 / (double)m - da;
            if (a < -1e-12) continue;
            double aa = a > 0.0 ? a : 0.0;
            double ent = -(double)k * b * std::log(b);
            if (aa > 0.0) ent -= (double)(m - k) * aa * std::log(aa);
            if (ent < best) best = ent;
        }
    }
    return best;
}

extern "C" double order_eval(const uint8_t* Dsig, const double* p, int m, int n,
                             const int32_t* order, double target, int want_r2,
                             double* r2_out) {
    static thread_local std::vector<int32_t> par, nxt, idx, cnt, pos, mass_par;
    static thread_local std::vector<double> mass, newmass, sumsq;
    par.resize(m); nxt.resize(m); idx.resize(m);
    cnt.resize(3 * m + 4); pos.resize(3 * m + 4);
    mass.resize(m + 2); newmass.resize(m + 2); sumsq.resize(m + 2);
    for (int i = 0; i < m; ++i) par[i] = 0;
    mass[0] = 1.0;
    int ng = 1;
    double Ephi = 0.0, Eneg = 0.0;
    for (int lev = 0; lev < n; ++lev) {
        const int col = order[lev];
        const int K = 3 * ng;
        std::memset(cnt.data(), 0, (size_t)K * sizeof(int32_t));
        // count
        for (int i = 0; i < m; ++i) {
            int key = par[i] * 3 + (int)Dsig[(size_t)i * n + col];
            cnt[key]++;
        }
        int acc = 0;
        for (int k = 0; k < K; ++k) { pos[k] = acc; acc += cnt[k]; }
        // scatter row ids by key (stable not required for correctness of sums)
        for (int i = 0; i < m; ++i) {
            int key = par[i] * 3 + (int)Dsig[(size_t)i * n + col];
            idx[pos[key]++] = i;
        }
        // zero sumsq for old parents
        for (int g = 0; g < ng; ++g) sumsq[g] = 0.0;
        int nc = 0;
        int r = 0;
        while (r < m) {
            int i0 = idx[r];
            int key = par[i0] * 3 + (int)Dsig[(size_t)i0 * n + col];
            double cw = 0.0;
            int e = r;
            while (e < m) {
                int i = idx[e];
                int key2 = par[i] * 3 + (int)Dsig[(size_t)i * n + col];
                if (key2 != key) break;
                cw += p[i];
                nxt[i] = nc;
                ++e;
            }
            newmass[nc] = cw;
            int pa = key / 3;
            sumsq[pa] += cw * cw;
            ++nc;
            r = e;
        }
        for (int g = 0; g < ng; ++g) {
            double gm = mass[g];
            if (gm <= 0.0) continue;
            double C = sumsq[g] / (gm * gm);
            Ephi += gm * phi_val(C);
            if (want_r2) Eneg += gm * (-std::log(C));
        }
        par.swap(nxt);
        mass.swap(newmass);
        ng = nc;
    }
    if (r2_out) *r2_out = Eneg - target;
    return Ephi - target;
}
