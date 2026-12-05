// Deep C++20/OpenMP lattice optimizer for Track 2 (LB-Q1):
// Searches general cyclic lattices Lambda_N(1, a_1, ..., a_{d-1}) AND 2-generator lattices
// directly maximizing continuous r_min AND minimizing K=1 rounded C_7^d edges!
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <random>
#include <vector>
#include <omp.h>

struct Hit {
    int d, N;
    double r_min;
    int n_lt2;
    int k1_edges;
    int greedy_is;
    std::vector<int> a;
};

static inline void eval_rmin(int d, int N, const int* a, double& out_rmin, int& out_nlt2, double abort_r) {
    int thresh = (int)std::ceil(abort_r * N / 7.0 - 1e-12);
    int best_min = N;
    int n_lt2 = 0;
    int cur[8] = {0};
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
            if (best_min < thresh) {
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

static void eval_k1_edges_and_is(int d, int N, const int* a, double phi, int& out_edges, int& out_is) {
    std::vector<uint8_t> pts(N * d);
    for (int t = 0; t < N; ++t) {
        for (int j = 0; j < d; ++j) {
            double x = (7.0 * ((int64_t)t * a[j] % N)) / (double)N + phi;
            int u = ((int)std::floor(x + 0.5)) % 7;
            if (u < 0) u += 7;
            pts[t * d + j] = (uint8_t)u;
        }
    }
    std::vector<std::vector<int>> adj(N);
    int edges = 0;
    for (int i = 0; i < N; ++i) {
        const uint8_t* pi = &pts[i * d];
        for (int k = i + 1; k < N; ++k) {
            const uint8_t* pk = &pts[k * d];
            bool ok = true;
            for (int j = 0; j < d; ++j) {
                int diff = std::abs((int)pi[j] - (int)pk[j]);
                if (diff > 1 && diff < 6) { ok = false; break; }
            }
            if (ok) {
                edges++;
                adj[i].push_back(k);
                adj[k].push_back(i);
            }
        }
    }
    // Min-degree greedy IS lower bound on K=1
    std::vector<int> deg(N);
    std::vector<uint8_t> alive(N, 1);
    for (int i = 0; i < N; ++i) deg[i] = (int)adj[i].size();
    int is_sz = 0;
    while (true) {
        int best_u = -1, best_deg = 1e9;
        for (int i = 0; i < N; ++i) {
            if (alive[i] && deg[i] < best_deg) { best_deg = deg[i]; best_u = i; }
        }
        if (best_u == -1) break;
        is_sz++;
        alive[best_u] = 0;
        for (int v : adj[best_u]) {
            if (alive[v]) {
                alive[v] = 0;
                for (int w : adj[v]) if (alive[w]) deg[w]--;
            }
        }
    }
    out_edges = edges;
    out_is = is_sz;
}

static std::vector<Hit> search_dim(int d, int N_lo, int N_hi, int restarts_per_N, int steps_per_restart, double thresh) {
    std::vector<int> Ns;
    for (int N = N_lo; N <= N_hi; ++N) Ns.push_back(N);
    std::vector<Hit> all_hits;
    #pragma omp parallel
    {
        std::mt19937_64 rng(987654321ULL + 100003ULL * omp_get_thread_num() + 777ULL * d);
        std::vector<Hit> th_hits;
        int a[8], cand[8];
        #pragma omp for schedule(dynamic, 1)
        for (size_t ni = 0; ni < Ns.size(); ++ni) {
            int N = Ns[ni];
            std::uniform_int_distribution<int> dist(1, N - 1);
            for (int r = 0; r < restarts_per_N; ++r) {
                a[0] = 1;
                for (int j = 1; j < d; ++j) a[j] = dist(rng);
                double best_r = 0.0; int best_lt2 = 999999;
                eval_rmin(d, N, a, best_r, best_lt2, 0.0);
                // Simulated annealing / hill climb maximizing r_min, then minimizing n_lt2
                for (int s = 0; s < steps_per_restart; ++s) {
                    std::memcpy(cand, a, d * sizeof(int));
                    int n_mut = (rng() % 5 == 0) ? 2 : 1;
                    for (int m = 0; m < n_mut; ++m) {
                        int j = 1 + (rng() % (d - 1));
                        if (rng() % 3 == 0) {
                            cand[j] = dist(rng);
                        } else {
                            int span = (s < steps_per_restart / 2) ? (N / 10 + 5) : 15;
                            int delta = (int)(rng() % (2 * span + 1)) - span;
                            cand[j] = (cand[j] + delta + N) % N;
                            if (cand[j] == 0) cand[j] = 1;
                        }
                    }
                    double cr = 0.0; int clt2 = 999999;
                    eval_rmin(d, N, cand, cr, clt2, best_r - 1e-12);
                    if (cr > best_r + 1e-12 || (std::abs(cr - best_r) < 1e-12 && clt2 < best_lt2)) {
                        best_r = cr; best_lt2 = clt2;
                        std::memcpy(a, cand, d * sizeof(int));
                    }
                }
                if (best_r >= thresh) {
                    Hit h;
                    h.d = d; h.N = N; h.r_min = best_r; h.n_lt2 = best_lt2;
                    h.a.assign(a, a + d);
                    eval_k1_edges_and_is(d, N, a, 0.0, h.k1_edges, h.greedy_is);
                    th_hits.push_back(std::move(h));
                }
            }
        }
        #pragma omp critical
        {
            for (auto& h : th_hits) all_hits.push_back(std::move(h));
        }
    }
    std::sort(all_hits.begin(), all_hits.end(), [](const Hit& x, const Hit& y) {
        if (x.greedy_is != y.greedy_is) return x.greedy_is > y.greedy_is;
        if (std::abs(x.r_min - y.r_min) > 1e-9) return x.r_min > y.r_min;
        return x.k1_edges < y.k1_edges;
    });
    std::vector<Hit> uniq;
    for (const auto& h : all_hits) {
        bool dup = false;
        for (const auto& e : uniq) {
            if (e.N == h.N && std::abs(e.r_min - h.r_min) < 1e-8 && e.k1_edges == h.k1_edges) {
                dup = true; break;
            }
        }
        if (!dup) uniq.push_back(h);
        if (uniq.size() >= 25) break;
    }
    return uniq;
}

static void dump(const char* title, const std::vector<Hit>& v) {
    printf("=== %s (top %zu) ===\n", title, v.size());
    for (size_t i = 0; i < std::min<size_t>(12, v.size()); ++i) {
        const auto& h = v[i];
        printf("  #%2zu: d=%d N=%4d (root=%.5f) r_min=%.6f n_lt2=%3d k1_E=%4d k1_IS>=%4d a=[",
               i + 1, h.d, h.N, std::pow((double)h.N, 1.0 / h.d), h.r_min, h.n_lt2, h.k1_edges, h.greedy_is);
        for (int j = 0; j < h.d; ++j) printf("%d%s", h.a[j], j + 1 < h.d ? "," : "");
        printf("]\n");
    }
    fflush(stdout);
}

int main() {
    omp_set_num_threads(24);
    double t0 = omp_get_wtime();

    auto h4 = search_dim(4, 108, 125, 2000, 400, 1.94);
    dump("d=4 General-Cyclic N in [108,125] (sorted by k1_IS)", h4);

    auto h5 = search_dim(5, 368, 410, 600, 500, 1.94);
    dump("d=5 General-Cyclic N in [368,410] (sorted by k1_IS)", h5);

    auto h6 = search_dim(6, 1198, 1320, 400, 600, 1.88);
    dump("d=6 General-Cyclic N in [1198,1320] (sorted by k1_IS)", h6);

    printf("Deep search complete in %.2fs\n", omp_get_wtime() - t0);
    return 0;
}
