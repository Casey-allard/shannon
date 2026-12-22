// Exact per-level order evaluator for fixed D and weight law p (n=21, m=7721).
#pragma once
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>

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

struct EvalScratch {
    std::vector<int32_t> par, nxt, idx, cnt, pos;
    std::vector<double> mass, newmass, sumsq;
    void init(int m) { par.resize(m); nxt.resize(m); idx.resize(m);
        cnt.resize(3*m+8); pos.resize(3*m+8); mass.resize(m+2); newmass.resize(m+2); sumsq.resize(m+2); }
};

// Returns Rphi. If r2_out non-null set R2. If order null uses identity.
static inline double eval_order(const uint8_t* D, const double* p, int m, int n,
                                const int32_t* order, double target, double* r2_out,
                                EvalScratch& sc) {
    for (int i = 0; i < m; ++i) sc.par[i] = 0;
    sc.mass[0] = 1.0;
    int ng = 1;
    double Ephi = 0.0, Eneg = 0.0;
    for (int lev = 0; lev < n; ++lev) {
        const int col = order ? order[lev] : lev;
        const int K = 3 * ng;
        std::memset(sc.cnt.data(), 0, (size_t)K * sizeof(int32_t));
        for (int i = 0; i < m; ++i) {
            int key = sc.par[i] * 3 + (int)D[(size_t)i * n + col];
            sc.cnt[key]++;
        }
        int acc = 0;
        for (int k = 0; k < K; ++k) { sc.pos[k] = acc; acc += sc.cnt[k]; }
        for (int i = 0; i < m; ++i) {
            int key = sc.par[i] * 3 + (int)D[(size_t)i * n + col];
            sc.idx[sc.pos[key]++] = i;
        }
        for (int g = 0; g < ng; ++g) sc.sumsq[g] = 0.0;
        int nc = 0, r = 0;
        while (r < m) {
            int i0 = sc.idx[r];
            int key = sc.par[i0] * 3 + (int)D[(size_t)i0 * n + col];
            double cw = 0.0;
            int e = r;
            while (e < m) {
                int i = sc.idx[e];
                if (sc.par[i] * 3 + (int)D[(size_t)i * n + col] != key) break;
                cw += p[i];
                sc.nxt[i] = nc;
                ++e;
            }
            sc.newmass[nc] = cw;
            int pa = key / 3;
            sc.sumsq[pa] += cw * cw;
            ++nc;
            r = e;
        }
        for (int g = 0; g < ng; ++g) {
            double gm = sc.mass[g];
            if (gm <= 0.0) continue;
            double C = sc.sumsq[g] / (gm * gm);
            Ephi += gm * phi_val(C);
            if (r2_out) Eneg += gm * (-std::log(C));
        }
        sc.par.swap(sc.nxt);
        sc.mass.swap(sc.newmass);
        ng = nc;
    }
    if (r2_out) *r2_out = Eneg - target;
    return Ephi - target;
}
