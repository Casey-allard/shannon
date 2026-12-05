// Fast C++20/OpenMP exhaustive & evolutionary scanner for high-r_min Bragg lattices
// Lambda_N(a_0, ..., a_{d-1}) = { (7*t/N) * a mod 7 : t = 0..N-1 } in d = 4, 5, 6, 7.
// Computes exact continuous L_inf shortest distance r_min(Lambda) = 7 * min_{t=1..N-1} max_j min(t*a_j%N, N - t*a_j%N) / N,
// plus number of short vectors < 2.0, plus exact K=1 rounded C_7^d edge count at phi=0 and phi=0.5!
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
#include <omp.h>

struct LatticeHit {
    int d;
    int N;
    double r_min;
    int n_lt2;
    int k1_edges_0;
    int k1_edges_half;
    std::vector<int> a;
};

static inline int min_c7_dist(int x, int y) {
    int diff = std::abs(x - y);
    return diff <= 3 ? diff : 7 - diff;
}

static inline void eval_lattice(int d, int N, const int* a, double& out_rmin, int& out_nlt2, double early_abort_thresh) {
    // r_min = 7.0 * min_t (max_j min(r, N-r)) / N
    // Equivalently min_num = min_{t=1..N/2} max_j min(r_j, N - r_j).
    // Note: since t and N-t give identical distances, we only scan t = 1 .. N/2!
    int thresh_num = (int)std::ceil(early_abort_thresh * N / 7.0 - 1e-12);
    int lt2_num = (int)std::ceil(2.0 * N / 7.0 - 1e-12); // < 2.0 <=> num < 2N/7 <=> num <= lt2_num - 1
    int best_min = N;
    int n_lt2 = 0;
    int cur[8];
    for (int j = 0; j < d; ++j) cur[j] = 0;
    int half = N / 2;
    for (int t = 1; t <= half; ++t) {
        int mx = 0;
        for (int j = 0; j < d; ++j) {
            int v = cur[j] + a[j];
            if (v >= N) v -= N;
            cur[j] = v;
            int dist = (v <= N - v) ? v : (N - v);
            if (dist > mx) mx = dist;
        }
        if (mx < best_min) {
            best_min = mx;
            if (best_min < thresh_num) {
                out_rmin = (7.0 * best_min) / (double)N;
                out_nlt2 = 999999;
                return;
            }
        }
        if (7 * mx < 2 * N) {
            n_lt2 += (2 * t == N) ? 1 : 2;
        }
    }
    out_rmin = (7.0 * best_min) / (double)N;
    out_nlt2 = n_lt2;
}

static int count_k1_edges(int d, int N, const int* a, double phi) {
    std::vector<uint8_t> pts(N * d);
    for (int t = 0; t < N; ++t) {
        for (int j = 0; j < d; ++j) {
            double x = (7.0 * ((int64_t)t * a[j] % N)) / (double)N + phi;
            int u = ((int)std::floor(x + 0.5)) % 7;
            if (u < 0) u += 7;
            pts[t * d + j] = (uint8_t)u;
        }
    }
    int edges = 0;
    for (int i = 0; i < N; ++i) {
        const uint8_t* pi = &pts[i * d];
        for (int k = i + 1; k < N; ++k) {
            const uint8_t* pk = &pts[k * d];
            bool adj = true;
            for (int j = 0; j < d; ++j) {
                int diff = std::abs((int)pi[j] - (int)pk[j]);
                if (diff > 1 && diff < 6) { adj = false; break; }
            }
            if (adj) edges++;
        }
    }
    return edges;
}

static void scan_power_cyclic(int d, int N_lo, int N_hi, double thresh, std::vector<LatticeHit>& hits) {
    std::vector<LatticeHit> local_hits;
    #pragma omp parallel
    {
        std::vector<LatticeHit> th_hits;
        int a[8];
        #pragma omp for schedule(dynamic, 1)
        for (int N = N_lo; N <= N_hi; ++N) {
            for (int g = 2; g < N; ++g) {
                if (std::gcd(g, N) != 1) continue;
                a[0] = 1;
                int64_t pw = 1;
                for (int j = 1; j < d; ++j) {
                    pw = (pw * g) % N;
                    a[j] = (int)pw;
                }
                double rmin = 0.0;
                int nlt2 = 0;
                eval_lattice(d, N, a, rmin, nlt2, thresh);
                if (rmin >= thresh) {
                    LatticeHit h;
                    h.d = d; h.N = N; h.r_min = rmin; h.n_lt2 = nlt2;
                    h.a.assign(a, a + d);
                    h.k1_edges_0 = count_k1_edges(d, N, a, 0.0);
                    h.k1_edges_half = count_k1_edges(d, N, a, 0.5);
                    th_hits.push_back(std::move(h));
                }
            }
        }
        #pragma omp critical
        {
            for (auto& h : th_hits) local_hits.push_back(std::move(h));
        }
    }
    std::sort(local_hits.begin(), local_hits.end(), [](const LatticeHit& x, const LatticeHit& y) {
        if (std::abs(x.r_min - y.r_min) > 1e-9) return x.r_min > y.r_min;
        if (x.n_lt2 != y.n_lt2) return x.n_lt2 < y.n_lt2;
        return x.k1_edges_0 < y.k1_edges_0;
    });
    // Deduplicate by (N, rounded r_min, n_lt2)
    for (const auto& h : local_hits) {
        bool dup = false;
        for (const auto& e : hits) {
            if (e.d == h.d && e.N == h.N && std::abs(e.r_min - h.r_min) < 1e-9 && e.n_lt2 == h.n_lt2) {
                dup = true; break;
            }
        }
        if (!dup) hits.push_back(h);
        if (hits.size() >= 30) break;
    }
}

static void scan_general_cyclic_random_hillclimb(int d, const std::vector<int>& Ns, int n_restarts_per_N, double thresh, std::vector<LatticeHit>& hits) {
    std::vector<LatticeHit> local_hits;
    #pragma omp parallel
    {
        std::mt19937_64 rng(123456789ULL + 10007ULL * omp_get_thread_num());
        std::vector<LatticeHit> th_hits;
        int a[8], cand[8];
        #pragma omp for schedule(dynamic, 1)
        for (size_t ni = 0; ni < Ns.size(); ++ni) {
            int N = Ns[ni];
            std::uniform_int_distribution<int> dist(1, N - 1);
            for (int r = 0; r < n_restarts_per_N; ++r) {
                a[0] = 1;
                for (int j = 1; j < d; ++j) a[j] = dist(rng);
                double best_r = 0.0; int best_lt2 = 999999;
                eval_lattice(d, N, a, best_r, best_lt2, 0.0);
                // Fast random coordinate perturbation hill-climb!
                for (int step = 0; step < 300; ++step) {
                    std::memcpy(cand, a, d * sizeof(int));
                    int j = 1 + (rng() % (d - 1));
                    if (step < 180) {
                        cand[j] = dist(rng);
                    } else {
                        int delta = (int)(rng() % 21) - 10;
                        cand[j] = (cand[j] + delta + N) % N;
                        if (cand[j] == 0) cand[j] = 1;
                    }
                    double cr = 0.0; int clt2 = 999999;
                    eval_lattice(d, N, cand, cr, clt2, best_r - 1e-12);
                    if (cr > best_r + 1e-12 || (std::abs(cr - best_r) < 1e-12 && clt2 < best_lt2)) {
                        best_r = cr; best_lt2 = clt2;
                        std::memcpy(a, cand, d * sizeof(int));
                    }
                }
                if (best_r >= thresh) {
                    LatticeHit h;
                    h.d = d; h.N = N; h.r_min = best_r; h.n_lt2 = best_lt2;
                    h.a.assign(a, a + d);
                    h.k1_edges_0 = count_k1_edges(d, N, a, 0.0);
                    h.k1_edges_half = count_k1_edges(d, N, a, 0.5);
                    th_hits.push_back(std::move(h));
                }
            }
        }
        #pragma omp critical
        {
            for (auto& h : th_hits) local_hits.push_back(std::move(h));
        }
    }
    std::sort(local_hits.begin(), local_hits.end(), [](const LatticeHit& x, const LatticeHit& y) {
        if (std::abs(x.r_min - y.r_min) > 1e-9) return x.r_min > y.r_min;
        if (x.n_lt2 != y.n_lt2) return x.n_lt2 < y.n_lt2;
        return x.k1_edges_0 < y.k1_edges_0;
    });
    for (const auto& h : local_hits) {
        bool dup = false;
        for (const auto& e : hits) {
            if (e.d == h.d && e.N == h.N && std::abs(e.r_min - h.r_min) < 1e-9 && e.n_lt2 == h.n_lt2) {
                dup = true; break;
            }
        }
        if (!dup) hits.push_back(h);
        if (hits.size() >= 40) break;
    }
}

static void print_hits(const char* label, const std::vector<LatticeHit>& hits, int max_print = 12) {
    printf("=== %s (found %zu unique) ===\n", label, hits.size());
    int cnt = std::min((int)hits.size(), max_print);
    for (int i = 0; i < cnt; ++i) {
        const auto& h = hits[i];
        printf("  #%2d: d=%d N=%4d (root=%.5f) r_min=%.6f n_lt2=%3d k1_E(0)=%4d k1_E(0.5)=%4d a=[",
               i + 1, h.d, h.N, std::pow((double)h.N, 1.0 / h.d), h.r_min, h.n_lt2, h.k1_edges_0, h.k1_edges_half);
        for (int j = 0; j < h.d; ++j) printf("%d%s", h.a[j], j + 1 < h.d ? "," : "");
        printf("]\n");
    }
    fflush(stdout);
}

int main() {
    omp_set_num_threads(24);
    double t0 = omp_get_wtime();

    // 1. Exhaustive power-cyclic d=4, N in [108, 125]
    std::vector<LatticeHit> h4;
    scan_power_cyclic(4, 108, 125, 1.92, h4);
    print_hits("d=4 Power-Cyclic N in [108,125]", h4, 10);

    // 2. Exhaustive power-cyclic d=5, N in [368, 415]
    std::vector<LatticeHit> h5;
    scan_power_cyclic(5, 368, 415, 1.94, h5);
    print_hits("d=5 Power-Cyclic N in [368,415]", h5, 12);

    // 3. Exhaustive power-cyclic d=6, N in [1198, 1380]
    std::vector<LatticeHit> h6p;
    scan_power_cyclic(6, 1198, 1380, 1.88, h6p);
    print_hits("d=6 Power-Cyclic N in [1198,1380]", h6p, 15);

    // 4. General cyclic hill-climb in d=6 for target N in [1198..1310] (step 1 + key primes/composites)
    std::vector<int> Ns6;
    for (int N = 1198; N <= 1300; ++N) {
        if (N % 7 != 0) Ns6.push_back(N);
    }
    std::vector<LatticeHit> h6g;
    scan_general_cyclic_random_hillclimb(6, Ns6, 400, 1.90, h6g);
    print_hits("d=6 General-Cyclic HillClimb N in [1198,1300]", h6g, 15);

    // 5. Exhaustive power-cyclic d=7, N in [3904, 4180]
    std::vector<LatticeHit> h7p;
    scan_power_cyclic(7, 3904, 4180, 1.88, h7p);
    print_hits("d=7 Power-Cyclic N in [3904,4180]", h7p, 12);

    printf("Total C++ scan time: %.2fs\n", omp_get_wtime() - t0);
    return 0;
}
