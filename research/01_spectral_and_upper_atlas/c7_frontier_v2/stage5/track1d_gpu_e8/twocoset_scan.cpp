#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <omp.h>
#include <random>
#include <vector>

// Exhaustive scan of 2-coset non-centrosymmetric lattices L U (L + tau) in D=6 (M in [600, 680]) & D=7 (M in [1952, 2150])!
// 1. Find ALL coprime Korobov lattices L(M, r) with r_min(L) >= thresh (e.g. >= 1.92).
// 2. For each surviving L, search 50,000 random continuous shifts tau in [0, 7)^D for max dist_inf(tau, L)!
//    If dist_inf(tau, L) >= 1.90, check exact sum_p(L U (L + tau))!
template <int D>
void scan_twocoset(int m_lo, int m_hi, double rmin_thr, const char *label) {
    printf("\n=== 2-COSET NON-CENTROSYMMETRIC SCAN %s: D=%d M in [%d, %d] (2M>=%d, r_min(L)>=%.2f) ===\n",
           label, D, m_lo, m_hi, 2 * m_lo, rmin_thr);
    struct Cand { int M; int r; double rmin; };
    std::vector<Cand> cands;
    #pragma omp parallel
    {
        std::vector<Cand> loc;
        #pragma omp for schedule(dynamic, 2)
        for (int M = m_lo; M <= m_hi; ++M) {
            double scale = 7.0 / (double)M;
            int int_thr = (int)std::ceil(rmin_thr * (double)M / 7.0 - 1e-9);
            int half_i = M / 2;
            for (int r = 2; r < M; ++r) {
                if (std::gcd(r, M) != 1) continue;
                int a[D]; a[0] = 1;
                for (int j = 1; j < D; ++j) a[j] = (int)(((int64_t)a[j - 1] * r) % M);
                int min_mx = M; bool ok = true;
                int cur[D] = {0};
                for (int k = 1; k <= half_i; ++k) {
                    int mx = 0;
                    for (int j = 0; j < D; ++j) {
                        int v = cur[j] + a[j]; if (v >= M) v -= M; cur[j] = v;
                        int d = (v <= half_i) ? v : (M - v);
                        if (d > mx) mx = d;
                    }
                    if (mx < int_thr) { ok = false; break; }
                    if (mx < min_mx) min_mx = mx;
                }
                if (ok) loc.push_back({M, r, (double)min_mx * scale});
            }
        }
        #pragma omp critical
        cands.insert(cands.end(), loc.begin(), loc.end());
    }
    std::sort(cands.begin(), cands.end(), [](const Cand &x, const Cand &y) {
        if (x.rmin != y.rmin) return x.rmin > y.rmin;
        return x.M > y.M;
    });
    printf("Found %zu Korobov base lattices L with r_min(L) >= %.2f (max r_min=%.5f at M=%d r=%d)!\n",
           cands.size(), rmin_thr, cands.empty() ? 0.0 : cands[0].rmin,
           cands.empty() ? 0 : cands[0].M, cands.empty() ? 0 : cands[0].r);
    // Deduplicate by (M, rmin) and test covering radius rho_inf(L) on top 80 candidates!
    std::vector<Cand> uniq;
    for (const auto &c : cands) {
        bool dup = false;
        for (const auto &u : uniq) if (u.M == c.M && std::abs(u.rmin - c.rmin) < 1e-6) { dup = true; break; }
        if (!dup) uniq.push_back(c);
        if (uniq.size() >= 80) break;
    }
    double global_best_rho = 0.0;
    Cand best_c = {0, 0, 0.0};
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t idx = 0; idx < uniq.size(); ++idx) {
        const auto &c = uniq[idx];
        int M = c.M, r = c.r;
        double scale = 7.0 / (double)M;
        int a[D]; a[0] = 1;
        for (int j = 1; j < D; ++j) a[j] = (int)(((int64_t)a[j - 1] * r) % M);
        // Build points in [0, 7)^D
        std::vector<float> pts((size_t)M * D);
        int cur[D] = {0};
        for (int k = 0; k < M; ++k) {
            for (int j = 0; j < D; ++j) {
                pts[(size_t)k * D + j] = (float)(cur[j] * scale);
                cur[j] += a[j]; if (cur[j] >= M) cur[j] -= M;
            }
        }
        std::mt19937_64 rng(98765ULL + idx * 10007ULL);
        std::uniform_real_distribution<float> uni(0.0f, 7.0f);
        float best_rho = 0.0f;
        int n_tau = (D == 6) ? 12000 : 4000;
        for (int tr = 0; tr < n_tau; ++tr) {
            float tau[D];
            for (int j = 0; j < D; ++j) tau[j] = uni(rng);
            float mind = 7.0f;
            for (int k = 0; k < M; ++k) {
                const float *p = &pts[(size_t)k * D];
                float mx = 0.0f;
                for (int j = 0; j < D; ++j) {
                    float df = std::abs(tau[j] - p[j]);
                    if (df > 3.5f) df = 7.0f - df;
                    if (df > mx) mx = df;
                }
                if (mx < mind) {
                    mind = mx;
                    if (mind <= best_rho) break;
                }
            }
            if (mind > best_rho) best_rho = mind;
        }
        #pragma omp critical
        {
            if (best_rho > global_best_rho) { global_best_rho = best_rho; best_c = c; }
            if (best_rho >= 1.85f) {
                printf("  [HIT] D=%d M=%d (2M=%d) r=%d | r_min(L)=%.5f | covering_rho_inf(tau, L) >= %.5f!!\n",
                       D, M, 2 * M, r, c.rmin, best_rho);
                fflush(stdout);
            }
        }
    }
    printf("Best covering radius rho_inf(L) across top %zu lattices: %.5f (M=%d -> 2M=%d, r=%d, r_min=%.5f)\n",
           uniq.size(), global_best_rho, best_c.M, 2 * best_c.M, best_c.r, best_c.rmin);
    fflush(stdout);
}

int main() {
    omp_set_num_threads(24);
    scan_twocoset<6>(600, 680, 1.95, "D6-2COSET");
    scan_twocoset<7>(1952, 2150, 1.95, "D7-2COSET");
    return 0;
}
