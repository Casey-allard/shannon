// ordereval.cpp -- fast exact R_phi / R2 / level contributions for ternary
// signed kernels D (digits 0,1,2) under coordinate orders, generic n.
// Build: clang++ -O3 -std=c++17 -dynamiclib -o libordereval.dylib ordereval.cpp
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <limits>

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

// D: m x n uint8 digits in {0,1,2} row-major.
// r: m doubles normalized probabilities.
// order: n int32 column indices.
// out (optional): if non-null, receives n values: level phi contributions
//   and n values neg contributions and n values EC contributions (3n).
// Returns Ephi (not subtract target) if out!=nullptr; else Rphi = Ephi - target.
extern "C" double eval_order(const uint8_t* D, const double* r, int m, int n,
                             const int32_t* order, double target, int want_r2,
                             double* r2_out, double* levels3) {
    static thread_local std::vector<int32_t> par, nxt, idx, cnt, pos;
    static thread_local std::vector<double> mass, newmass, sumsq;
    par.resize(m); nxt.resize(m); idx.resize(m);
    cnt.resize(3 * m + 8); pos.resize(3 * m + 8);
    mass.resize(m + 4); newmass.resize(m + 4); sumsq.resize(m + 4);
    for (int i = 0; i < m; ++i) par[i] = 0;
    double total_mass = 0.0;
    for (int i = 0; i < m; ++i) total_mass += r[i];
    mass[0] = total_mass;
    int ng = 1;
    double Ephi = 0.0, Eneg = 0.0;
    for (int lev = 0; lev < n; ++lev) {
        const int col = order[lev];
        const int K = 3 * ng;
        std::memset(cnt.data(), 0, (size_t)K * sizeof(int32_t));
        for (int i = 0; i < m; ++i) {
            int key = par[i] * 3 + (int)D[(size_t)i * n + col];
            cnt[key]++;
        }
        int acc = 0;
        for (int k = 0; k < K; ++k) { pos[k] = acc; acc += cnt[k]; }
        for (int i = 0; i < m; ++i) {
            int key = par[i] * 3 + (int)D[(size_t)i * n + col];
            idx[pos[key]++] = i;
        }
        for (int g = 0; g < ng; ++g) sumsq[g] = 0.0;
        int nc = 0;
        int rr = 0;
        double lev_phi = 0.0;
        while (rr < m) {
            int i0 = idx[rr];
            int key = par[i0] * 3 + (int)D[(size_t)i0 * n + col];
            double cw = 0.0;
            int e = rr;
            while (e < m) {
                int i = idx[e];
                int key2 = par[i] * 3 + (int)D[(size_t)i * n + col];
                if (key2 != key) break;
                cw += r[i];
                nxt[i] = nc;
                ++e;
            }
            newmass[nc] = cw;
            int pa = key / 3;
            sumsq[pa] += cw * cw;
            ++nc;
            rr = e;
        }
        double lev_neg = 0.0, lev_ec = 0.0;
        for (int g = 0; g < ng; ++g) {
            double gm = mass[g];
            if (gm <= 0.0) continue;
            double C = sumsq[g] / (gm * gm);
            double pp = gm * phi_val(C);
            Ephi += pp;
            lev_phi += pp;
            if (want_r2) {
                double nn = gm * (-std::log(C));
                Eneg += nn;
                if (levels3) lev_neg += nn;
            }
            if (levels3) lev_ec += gm * C;
        }
        if (levels3) {
            levels3[lev] = lev_phi;
            levels3[n + lev] = lev_neg;
            levels3[2 * n + lev] = lev_ec;
        }
        par.swap(nxt);
        mass.swap(newmass);
        ng = nc;
        if (ng == m) {
            for (int l2 = lev + 1; l2 < n; ++l2) {
                if (levels3) {
                    levels3[l2] = 0.0; levels3[n + l2] = 0.0;
                    levels3[2 * n + l2] = total_mass;
                }
            }
            break;
        }
    }
    if (r2_out) *r2_out = Eneg - target;
    if (levels3) return Ephi;
    return Ephi - target;
}

extern "C" double eval_rphi(const uint8_t* D, const double* r, int m, int n,
                            const int32_t* order, double target) {
    return eval_order(D, r, m, n, order, target, 0, nullptr, nullptr);
}

// Compute level phi contributions only (returns Ephi). levels must have n doubles.
extern "C" double eval_levels(const uint8_t* D, const double* r, int m, int n,
                              const int32_t* order, double* levels) {
    return eval_order(D, r, m, n, order, 0.0, 0, nullptr, levels ? levels : nullptr);
}

// Returns Rphi and writes the depth at which the partition becomes discrete
// (all groups singleton; n if never before the last level).
extern "C" double eval_rphi_depth(const uint8_t* D, const double* r, int m, int n,
                                  const int32_t* order, double target, int* depth_out) {
    static thread_local std::vector<int32_t> par, nxt, idx, cnt, pos;
    static thread_local std::vector<double> mass, newmass, sumsq;
    par.resize(m); nxt.resize(m); idx.resize(m);
    cnt.resize(3 * m + 8); pos.resize(3 * m + 8);
    mass.resize(m + 4); newmass.resize(m + 4); sumsq.resize(m + 4);
    for (int i = 0; i < m; ++i) par[i] = 0;
    double tm = 0.0;
    for (int i = 0; i < m; ++i) tm += r[i];
    mass[0] = tm;
    int ng = 1;
    double Ephi = 0.0;
    int depth = n;
    if (ng == m) depth = 0;
    for (int lev = 0; lev < n; ++lev) {
        const int col = order[lev];
        const int K = 3 * ng;
        std::memset(cnt.data(), 0, (size_t)K * sizeof(int32_t));
        for (int i = 0; i < m; ++i) {
            int key = par[i] * 3 + (int)D[(size_t)i * n + col];
            cnt[key]++;
        }
        int acc = 0;
        for (int k = 0; k < K; ++k) { pos[k] = acc; acc += cnt[k]; }
        for (int i = 0; i < m; ++i) {
            int key = par[i] * 3 + (int)D[(size_t)i * n + col];
            idx[pos[key]++] = i;
        }
        for (int g = 0; g < ng; ++g) sumsq[g] = 0.0;
        int nc = 0, rr = 0;
        while (rr < m) {
            int i0 = idx[rr];
            int key = par[i0] * 3 + (int)D[(size_t)i0 * n + col];
            double cw = 0.0;
            int e = rr;
            while (e < m) {
                int i = idx[e];
                int key2 = par[i] * 3 + (int)D[(size_t)i * n + col];
                if (key2 != key) break;
                cw += r[i];
                nxt[i] = nc;
                ++e;
            }
            newmass[nc] = cw;
            int pa = key / 3;
            sumsq[pa] += cw * cw;
            ++nc;
            rr = e;
        }
        for (int g = 0; g < ng; ++g) {
            double gm = mass[g];
            if (gm <= 0.0) continue;
            double C = sumsq[g] / (gm * gm);
            Ephi += gm * phi_val(C);
        }
        par.swap(nxt); mass.swap(newmass); ng = nc;
        if (ng == m) { depth = lev + 1; break; }
    }
    if (depth_out) *depth_out = depth;
    return Ephi - target;
}
