// order_eval_n24.cpp -- fast exact R_phi (and optional R2) for coordinate
// permutations of a fixed signed kernel D on n=24 coordinates.
// Dsig: m x n uint8 digits in {0,1,2} (= signed digit {-1,0,+1} + 1).
// p:    m doubles, normalized weight law p_i = u1^{wt_i} / Z.
// phi_val supports m=2..7 (exact n24 phi7), matching n24_lib.phi7.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

static inline double phi_val(double C) {
    if (C >= 1.0 - 1e-15) return 0.0;
    if (C <= 1.0 / 7.0 + 1e-15) return std::log(7.0);
    double best = 1e300;
    for (int m = 2; m <= 7; ++m) {
        const double dm = (double)m;
        for (int k = 1; k < m; ++k) {
            const int l = m - k;
            const double V = dm * C - 1.0;
            if (V < -1e-14) continue;
            const double Vp = V > 0.0 ? V : 0.0;
            const double d = std::sqrt(Vp / ((double)k * (double)l));
            double a = (1.0 - (double)k * d) / dm;
            double b = a + d;
            if (a < -1e-12 || b > 1.0 + 1e-12) continue;
            const double aa = a > 0.0 ? a : 0.0;
            const double bb = b < 1.0 ? b : 1.0;
            double H = 0.0;
            if (bb > 0.0) H -= (double)k * bb * std::log(bb);
            if (aa > 0.0) H -= (double)l * aa * std::log(aa);
            if (H < best) best = H;
        }
    }
    if (best > 1e299) return C > 0.0 ? -std::log(C) : 0.0;
    return best;
}

extern "C" double order_eval(const uint8_t* Dsig, const double* p, int m, int n,
                             const int32_t* order, double target, int want_r2,
                             double* r2_out) {
    std::vector<int32_t> par(m), idx(m), cnt(3 * m + 4), pos(3 * m + 4);
    std::vector<double> mass(m + 2), newmass(m + 2), sumsq(m + 2);
    for (int i = 0; i < m; ++i) par[i] = 0;
    mass[0] = 1.0;
    int ng = 1;
    long double Ephi = 0.0L, Eneg = 0.0L;
    for (int lev = 0; lev < n; ++lev) {
        const int col = order[lev];
        const int K = 3 * ng;
        std::memset(cnt.data(), 0, (size_t)K * sizeof(int32_t));
        for (int i = 0; i < m; ++i) cnt[par[i] * 3 + (int)Dsig[(size_t)i * n + col]]++;
        int acc = 0;
        for (int k = 0; k < K; ++k) { pos[k] = acc; acc += cnt[k]; }
        for (int i = 0; i < m; ++i) {
            const int key = par[i] * 3 + (int)Dsig[(size_t)i * n + col];
            idx[pos[key]++] = i;
        }
        for (int g = 0; g < ng; ++g) sumsq[g] = 0.0;
        int newg = 0, off = 0;
        for (int key = 0; key < K; ++key) {
            const int c = cnt[key];
            if (c == 0) continue;
            double w = 0.0;
            for (int t = 0; t < c; ++t) w += p[idx[off + t]];
            const int g = key / 3;
            sumsq[g] += w * w;
            newmass[newg] = w;
            for (int t = 0; t < c; ++t) par[idx[off + t]] = newg;
            newg++; off += c;
        }
        for (int g = 0; g < ng; ++g) {
            const double gm = mass[g];
            if (gm <= 0.0) continue;
            const double C = sumsq[g] / (gm * gm);
            Ephi += (long double)gm * (long double)phi_val(C);
            if (want_r2 && C > 0.0) Eneg += (long double)gm * (long double)(-std::log(C));
        }
        for (int g = 0; g < newg; ++g) mass[g] = newmass[g];
        ng = newg;
    }
    if (want_r2 && r2_out) *r2_out = (double)(Eneg - (long double)target);
    return (double)(Ephi - (long double)target);
}
