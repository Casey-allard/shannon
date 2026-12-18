#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <omp.h>
#include <random>
#include <vector>

template <int D>
void scan_korobov_coprime(int m_lo, int m_hi, double min_rmin_thresh, const char *label) {
    printf("\n=== COPRIME KOROBOV SCAN %s: D=%d M in [%d, %d] (r_min>=%.3f) ===\n", label, D, m_lo, m_hi, min_rmin_thresh);
    struct Hit { double sum_p; double rmin; int M; int r; int n_lt2; };
    std::vector<Hit> all_hits;
    #pragma omp parallel
    {
        std::vector<Hit> loc;
        #pragma omp for schedule(dynamic, 4)
        for (int M = m_lo; M <= m_hi; ++M) {
            double scale = 7.0 / (double)M;
            int int_thr = (int)std::ceil(min_rmin_thresh * (double)M / 7.0 - 1e-9);
            int int_lt2 = (int)std::ceil(2.0 * (double)M / 7.0 - 1e-9);
            int half_i = M / 2;
            for (int r = 2; r < M; ++r) {
                if (std::gcd(r, M) != 1) continue;
                int a[D]; a[0] = 1;
                for (int j = 1; j < D; ++j) a[j] = (int)(((int64_t)a[j - 1] * r) % M);
                int min_max_x = M;
                bool ok = true;
                int cur[D] = {0};
                for (int k = 1; k <= half_i; ++k) {
                    int mx = 0;
                    for (int j = 0; j < D; ++j) {
                        int v = cur[j] + a[j]; if (v >= M) v -= M; cur[j] = v;
                        int d = (v <= half_i) ? v : (M - v);
                        if (d > mx) mx = d;
                    }
                    if (mx < int_thr) { ok = false; break; }
                    if (mx < min_max_x) min_max_x = mx;
                }
                if (!ok) continue;
                double sp = 0.0; int nlt2 = 0;
                for (int j = 0; j < D; ++j) cur[j] = 0;
                for (int k = 1; k < M; ++k) {
                    int mx = 0, dd[D];
                    for (int j = 0; j < D; ++j) {
                        int v = cur[j] + a[j]; if (v >= M) v -= M; cur[j] = v;
                        int d = (v <= half_i) ? v : (M - v); dd[j] = d;
                        if (d > mx) mx = d;
                    }
                    if (mx < int_lt2) {
                        nlt2++;
                        double pr = 1.0;
                        for (int j = 0; j < D; ++j) {
                            double w = 2.0 - (double)dd[j] * scale;
                            if (w <= 0.0) { pr = 0.0; break; }
                            if (w < 1.0) pr *= w;
                        }
                        sp += pr;
                    }
                }
                loc.push_back({sp, (double)min_max_x * scale, M, r, nlt2});
            }
        }
        #pragma omp critical
        all_hits.insert(all_hits.end(), loc.begin(), loc.end());
    }
    std::sort(all_hits.begin(), all_hits.end(), [](const Hit &a, const Hit &b) {
        if (a.sum_p != b.sum_p) return a.sum_p < b.sum_p;
        return a.rmin > b.rmin;
    });
    printf("Found %zu coprime Korobov hits (r_min>=%.3f). TOP 5 by lowest sum_p:\n", all_hits.size(), min_rmin_thresh);
    for (int i = 0; i < std::min((int)all_hits.size(), 5); ++i) {
        const auto &h = all_hits[i];
        printf("  #%d: M=%5d r=%5d | r_min=%.5f #<2=%3d sum_p=%.5f | est_IS~%7.1f (rate=%.6f)\n",
               i + 1, h.M, h.r, h.rmin, h.n_lt2, h.sum_p, h.M * std::max(0.0, 1.0 - 0.5 * h.sum_p),
               std::pow(std::max(1.0, h.M * std::max(0.0, 1.0 - 0.5 * h.sum_p)), 1.0 / D));
    }
    fflush(stdout);
}

template <int D>
void scan_general_rank1(int M, int n_trials, double min_rmin_thresh, const char *label) {
    double scale = 7.0 / (double)M;
    int int_thr = (int)std::ceil(min_rmin_thresh * (double)M / 7.0 - 1e-9);
    int int_lt2 = (int)std::ceil(2.0 * (double)M / 7.0 - 1e-9);
    int half_i = M / 2;
    struct Hit { double sum_p; double rmin; int a[D]; int n_lt2; };
    std::vector<Hit> all_hits;
    #pragma omp parallel
    {
        std::mt19937_64 rng(1234567ULL + (uint64_t)omp_get_thread_num() * 999983ULL + D * 17);
        std::vector<Hit> loc;
        #pragma omp for schedule(static)
        for (int tr = 0; tr < n_trials; ++tr) {
            int a[D]; a[0] = 1;
            for (int j = 1; j < D; ++j) a[j] = 1 + (int)(rng() % (uint64_t)(M - 1));
            int min_max_x = M;
            bool ok = true;
            int cur[D] = {0};
            for (int k = 1; k <= half_i; ++k) {
                int mx = 0;
                for (int j = 0; j < D; ++j) {
                    int v = cur[j] + a[j]; if (v >= M) v -= M; cur[j] = v;
                    int d = (v <= half_i) ? v : (M - v);
                    if (d > mx) mx = d;
                }
                if (mx < int_thr) { ok = false; break; }
                if (mx < min_max_x) min_max_x = mx;
            }
            if (!ok) continue;
            double sp = 0.0; int nlt2 = 0;
            for (int j = 0; j < D; ++j) cur[j] = 0;
            for (int k = 1; k < M; ++k) {
                int mx = 0, dd[D];
                for (int j = 0; j < D; ++j) {
                    int v = cur[j] + a[j]; if (v >= M) v -= M; cur[j] = v;
                    int d = (v <= half_i) ? v : (M - v); dd[j] = d;
                    if (d > mx) mx = d;
                }
                if (mx < int_lt2) {
                    nlt2++;
                    double pr = 1.0;
                    for (int j = 0; j < D; ++j) {
                        double w = 2.0 - (double)dd[j] * scale;
                        if (w <= 0.0) { pr = 0.0; break; }
                        if (w < 1.0) pr *= w;
                    }
                    sp += pr;
                }
            }
            Hit h; h.sum_p = sp; h.rmin = (double)min_max_x * scale; h.n_lt2 = nlt2;
            for (int j = 0; j < D; ++j) h.a[j] = a[j];
            loc.push_back(h);
        }
        #pragma omp critical
        all_hits.insert(all_hits.end(), loc.begin(), loc.end());
    }
    std::sort(all_hits.begin(), all_hits.end(), [](const Hit &x, const Hit &y) { return x.sum_p < y.sum_p; });
    printf("[GEN-RANK1 %s] D=%d M=%d (%dM random trials, r_min>=%.2f): %zu hits! best sum_p=%.4f r_min=%.4f #<2=%d\n",
           label, D, M, n_trials / 1000000, min_rmin_thresh, all_hits.size(),
           all_hits.empty() ? 999.0 : all_hits[0].sum_p,
           all_hits.empty() ? 0.0 : all_hits[0].rmin,
           all_hits.empty() ? 0 : all_hits[0].n_lt2);
    fflush(stdout);
}

int main() {
    omp_set_num_threads(24);
    scan_korobov_coprime<6>(1198, 1450, 1.75, "D6");
    scan_korobov_coprime<7>(3904, 4450, 1.75, "D7");
    scan_korobov_coprime<8>(12723, 14000, 1.80, "D8");
    scan_general_rank1<6>(1223, 20000000, 1.85, "D6-prime1223");
    scan_general_rank1<7>(3967, 10000000, 1.85, "D7-prime3967");
    scan_general_rank1<8>(12809, 5000000, 1.85, "D8-prime12809");
    return 0;
}
