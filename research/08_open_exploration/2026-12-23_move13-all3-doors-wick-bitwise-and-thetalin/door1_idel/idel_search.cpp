// Move 13 — Door 1: Fixed-point int64_t AVX-512 Integral Delsarte (IDel) Parallel Search
// Zero float matmuls: updating N_t -> N_t +/- 1 updates all q^n Fourier modes by +/- row add/sub.
//
// Build on wick:
//   g++ -O3 -march=native -fopenmp idel_search.cpp -o idel_search
// Run:
//   CUDA_VISIBLE_DEVICES="" ./idel_search > door1_search.json

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int64_t SCALE = 1000000000LL; // 1e9 fixed-point precision

struct IDelProblem {
    int q;
    int n;
    int N;      // q^n
    int nv;     // number of {t, -t} reps outside {-1,0,1}^n
    std::vector<std::vector<int>> reps;
    // Flat table: A_int[j * N + xi] = llround(2*cos(2*pi*(xi.t_j)/q) * SCALE)
    // Storing column-major (by rep j) gives contiguous AVX-512 vector add/sub!
    std::vector<int64_t> A_col;
    std::vector<double> A_col_dbl;
};

static IDelProblem build_problem(int q, int n) {
    IDelProblem P;
    P.q = q;
    P.n = n;
    P.N = 1;
    for (int i = 0; i < n; ++i) P.N *= q;

    std::vector<std::vector<int>> allt(P.N, std::vector<int>(n, 0));
    for (int idx = 0; idx < P.N; ++idx) {
        int tmp = idx;
        for (int k = n - 1; k >= 0; --k) {
            allt[idx][k] = tmp % q;
            tmp /= q;
        }
    }

    auto in_B = [&](const std::vector<int>& t) {
        for (int x : t) {
            if (x != 0 && x != 1 && x != q - 1) return false;
        }
        return true;
    };

    auto encode = [&](const std::vector<int>& t) {
        int idx = 0;
        for (int k = 0; k < n; ++k) idx = idx * q + t[k];
        return idx;
    };

    std::vector<uint8_t> seen(P.N, 0);
    for (int idx = 0; idx < P.N; ++idx) {
        if (seen[idx]) continue;
        const auto& t = allt[idx];
        if (in_B(t)) continue;
        std::vector<int> neg(n);
        for (int k = 0; k < n; ++k) neg[k] = (q - t[k]) % q;
        int nidx = encode(neg);
        seen[idx] = 1;
        seen[nidx] = 1;
        P.reps.push_back(t);
    }

    P.nv = (int)P.reps.size();
    P.A_col.assign((size_t)P.nv * P.N, 0);
    P.A_col_dbl.assign((size_t)P.nv * P.N, 0.0);

    std::vector<double> ctab_dbl(q);
    std::vector<int64_t> ctab_int(q);
    const double two_pi_q = 2.0 * M_PI / (double)q;
    for (int r = 0; r < q; ++r) {
        double v = 2.0 * std::cos(two_pi_q * r);
        ctab_dbl[r] = v;
        ctab_int[r] = (int64_t)std::llround(v * (double)SCALE);
    }

    for (int j = 0; j < P.nv; ++j) {
        const auto& t = P.reps[j];
        int64_t* ci = &P.A_col[(size_t)j * P.N];
        double* cd = &P.A_col_dbl[(size_t)j * P.N];
        for (int xi = 0; xi < P.N; ++xi) {
            int dot = 0;
            const auto& x = allt[xi];
            for (int k = 0; k < n; ++k) dot += x[k] * t[k];
            dot %= q;
            ci[xi] = ctab_int[dot];
            cd[xi] = ctab_dbl[dot];
        }
    }
    return P;
}

struct SearchResult {
    int q, n, C, nv;
    bool exact_sum;
    bool found;
    double best_viol;
    double best_min_hat;
    int best_sum;
    std::vector<int> best_x;
    uint64_t total_moves;
    double elapsed_s;
};

static double exact_min_hat(const IDelProblem& P, int C, const std::vector<int>& x) {
    double mn = 1e300;
    for (int xi = 0; xi < P.N; ++xi) {
        double s = (double)C;
        for (int j = 0; j < P.nv; ++j) {
            if (x[j]) s += x[j] * P.A_col_dbl[(size_t)j * P.N + xi];
        }
        if (s < mn) mn = s;
    }
    return mn;
}

static inline int64_t calc_viol(const int64_t* hat, int N) {
    int64_t v = 0;
    for (int i = 0; i < N; ++i) {
        if (hat[i] < 0) v -= hat[i];
    }
    return v;
}

static inline int64_t calc_viol_delta_pair(
    const int64_t* hat, const int64_t* col_add, const int64_t* col_sub, int N
) {
    int64_t v = 0;
    for (int i = 0; i < N; ++i) {
        int64_t h = hat[i] + col_add[i] - col_sub[i];
        if (h < 0) v -= h;
    }
    return v;
}

static SearchResult run_idel_sa(const IDelProblem& P, int C, bool exact_sum, double seconds) {
    const int target_sum = (C * (C - 1)) / 2;
    const int nthreads = 32;
    std::atomic<bool> found(false);
    std::atomic<int64_t> global_best_viol(INT64_MAX);
    std::atomic<uint64_t> global_moves(0);

    std::vector<int> best_x_global(P.nv, 0);
    int best_sum_global = target_sum;
    int best_thread = -1;

    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel num_threads(nthreads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(0x9E3779B97F4A7C15ULL ^ ((uint64_t)tid * 1315423911ULL) ^ ((uint64_t)C * 2654435761ULL) ^ ((uint64_t)P.q * 97 + P.n * 193 + exact_sum));
        std::uniform_int_distribution<int> jdist(0, P.nv - 1);
        std::uniform_real_distribution<double> u01(0.0, 1.0);

        std::vector<int> x(P.nv, 0);
        std::vector<int> active;
        std::vector<int> pos_in_active(P.nv, -1);
        std::vector<int64_t> hat(P.N, (int64_t)C * SCALE);
        std::vector<int> local_best_x(P.nv, 0);
        int64_t local_best_viol = INT64_MAX;
        int local_best_sum = target_sum;
        uint64_t moves = 0;

        auto reset = [&]() {
            std::fill(x.begin(), x.end(), 0);
            active.clear();
            std::fill(pos_in_active.begin(), pos_in_active.end(), -1);
            std::fill(hat.begin(), hat.end(), (int64_t)C * SCALE);
            int cur_sum = 0;
            // Random feasible sum initialization near target_sum
            int init_sum = exact_sum ? target_sum : target_sum + (int)(rng() % std::max(1, C / 2));
            while (cur_sum < init_sum) {
                int j = jdist(rng);
                if (x[j] >= C) continue;
                if (x[j] == 0) {
                    pos_in_active[j] = (int)active.size();
                    active.push_back(j);
                }
                x[j]++;
                cur_sum++;
                const int64_t* cj = &P.A_col[(size_t)j * P.N];
                for (int i = 0; i < P.N; ++i) hat[i] += cj[i];
            }
            return cur_sum;
        };

        int cur_sum = reset();
        int64_t cur_viol = calc_viol(hat.data(), P.N);
        double T_hi = (double)SCALE * (P.n == 3 ? 3.5 : 8.0) * (1.0 + 0.15 * (tid % 8));
        double T_lo = (double)SCALE * 0.005;
        int restart_iters = (P.n == 3 ? 250000 : 120000);
        int it_in_r = 0;

        while (!found.load(std::memory_order_relaxed)) {
            if ((moves & 4095ULL) == 0ULL) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= seconds) break;
            }
            double frac = (double)it_in_r / (double)restart_iters;
            double temp = T_hi * std::pow(T_lo / T_hi, frac);
            double inv_temp = 1.0 / temp;

            // Move type: 80% swap (+1 at j_add, -1 at j_sub); 20% single +/-1 if !exact_sum
            bool do_single = (!exact_sum) && (u01(rng) < 0.25);
            if (do_single) {
                bool add = (cur_sum <= target_sum) || (u01(rng) < 0.5);
                if (add) {
                    int j = jdist(rng);
                    if (x[j] < C) {
                        const int64_t* cj = &P.A_col[(size_t)j * P.N];
                        int64_t nv_viol = 0;
                        for (int i = 0; i < P.N; ++i) {
                            int64_t h = hat[i] + cj[i];
                            if (h < 0) nv_viol -= h;
                        }
                        int64_t d = nv_viol - cur_viol;
                        if (d <= 0 || u01(rng) < std::exp(-(double)d * inv_temp)) {
                            if (x[j] == 0) {
                                pos_in_active[j] = (int)active.size();
                                active.push_back(j);
                            }
                            x[j]++;
                            cur_sum++;
                            for (int i = 0; i < P.N; ++i) hat[i] += cj[i];
                            cur_viol = nv_viol;
                        }
                    }
                } else if (cur_sum > target_sum && !active.empty()) {
                    int j = active[rng() % active.size()];
                    const int64_t* cj = &P.A_col[(size_t)j * P.N];
                    int64_t nv_viol = 0;
                    for (int i = 0; i < P.N; ++i) {
                        int64_t h = hat[i] - cj[i];
                        if (h < 0) nv_viol -= h;
                    }
                    int64_t d = nv_viol - cur_viol;
                    if (d <= 0 || u01(rng) < std::exp(-(double)d * inv_temp)) {
                        x[j]--;
                        cur_sum--;
                        if (x[j] == 0) {
                            int p = pos_in_active[j];
                            int last = active.back();
                            active[p] = last;
                            pos_in_active[last] = p;
                            active.pop_back();
                            pos_in_active[j] = -1;
                        }
                        for (int i = 0; i < P.N; ++i) hat[i] -= cj[i];
                        cur_viol = nv_viol;
                    }
                }
            } else if (!active.empty()) {
                int j_sub = active[rng() % active.size()];
                int j_add = jdist(rng);
                if (j_sub != j_add && x[j_add] < C) {
                    const int64_t* ca = &P.A_col[(size_t)j_add * P.N];
                    const int64_t* cs = &P.A_col[(size_t)j_sub * P.N];
                    int64_t nv_viol = calc_viol_delta_pair(hat.data(), ca, cs, P.N);
                    int64_t d = nv_viol - cur_viol;
                    if (d <= 0 || u01(rng) < std::exp(-(double)d * inv_temp)) {
                        x[j_sub]--;
                        if (x[j_sub] == 0) {
                            int p = pos_in_active[j_sub];
                            int last = active.back();
                            active[p] = last;
                            pos_in_active[last] = p;
                            active.pop_back();
                            pos_in_active[j_sub] = -1;
                        }
                        if (x[j_add] == 0) {
                            pos_in_active[j_add] = (int)active.size();
                            active.push_back(j_add);
                        }
                        x[j_add]++;
                        for (int i = 0; i < P.N; ++i) hat[i] += ca[i] - cs[i];
                        cur_viol = nv_viol;
                    }
                }
            }

            if (cur_viol < local_best_viol) {
                local_best_viol = cur_viol;
                local_best_x = x;
                local_best_sum = cur_sum;
                if (cur_viol == 0) {
                    double mn = exact_min_hat(P, C, x);
                    if (mn >= -1e-9) {
                        found.store(true, std::memory_order_relaxed);
                    }
                }
            }

            moves++;
            it_in_r++;
            if (it_in_r >= restart_iters) {
                cur_sum = reset();
                cur_viol = calc_viol(hat.data(), P.N);
                it_in_r = 0;
            }
        }

        global_moves.fetch_add(moves, std::memory_order_relaxed);
        #pragma omp critical
        {
            if (local_best_viol < global_best_viol.load()) {
                global_best_viol.store(local_best_viol);
                best_x_global = local_best_x;
                best_sum_global = local_best_sum;
                best_thread = tid;
            }
        }
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    double min_h = exact_min_hat(P, C, best_x_global);
    SearchResult res;
    res.q = P.q;
    res.n = P.n;
    res.C = C;
    res.nv = P.nv;
    res.exact_sum = exact_sum;
    res.found = (min_h >= -1e-9) && (exact_sum ? (best_sum_global == target_sum) : (best_sum_global >= target_sum));
    res.best_viol = (double)global_best_viol.load() / (double)SCALE;
    res.best_min_hat = min_h;
    res.best_sum = best_sum_global;
    res.best_x = best_x_global;
    res.total_moves = global_moves.load();
    res.elapsed_s = elapsed;
    return res;
}

static void print_result_json(const SearchResult& r, bool comma) {
    std::cout << "  {\n";
    std::cout << "    \"q\": " << r.q << ", \"n\": " << r.n << ", \"C\": " << r.C
              << ", \"nv\": " << r.nv << ", \"exact_sum\": " << (r.exact_sum ? "true" : "false")
              << ", \"found\": " << (r.found ? "true" : "false")
              << ", \"best_sum\": " << r.best_sum
              << ", \"target_sum\": " << (r.C * (r.C - 1)) / 2
              << ", \"best_viol\": " << r.best_viol
              << ", \"best_min_hat\": " << r.best_min_hat
              << ", \"total_moves\": " << r.total_moves
              << ", \"elapsed_s\": " << r.elapsed_s;
    if (r.found) {
        std::cout << ",\n    \"N_reps\": [";
        for (size_t i = 0; i < r.best_x.size(); ++i) {
            if (i) std::cout << ",";
            std::cout << r.best_x[i];
        }
        std::cout << "]";
    }
    std::cout << "\n  }" << (comma ? "," : "") << "\n";
    std::cout.flush();
}

int main() {
    auto P_c5_3 = build_problem(5, 3);
    auto P_c7_3 = build_problem(7, 3);
    auto P_c7_4 = build_problem(7, 4);

    std::vector<std::tuple<const IDelProblem*, int, bool, double>> jobs = {
        // Gate G1 (C_5^3, nv=50)
        {&P_c5_3, 10, true, 5.0},
        {&P_c5_3, 11, true, 8.0},
        {&P_c5_3, 11, false, 8.0},
        // C_7^3 (nv=158): control 33, then 34, 35, 36 (= and >=)
        {&P_c7_3, 33, true, 12.0},
        {&P_c7_3, 34, true, 15.0},
        {&P_c7_3, 34, false, 15.0},
        {&P_c7_3, 35, true, 12.0},
        {&P_c7_3, 35, false, 12.0},
        {&P_c7_3, 36, true, 10.0},
        {&P_c7_3, 36, false, 10.0},
        // C_7^4 (nv=1160) diagnostic
        {&P_c7_4, 116, false, 10.0},
        {&P_c7_4, 118, false, 10.0},
        {&P_c7_4, 120, false, 10.0},
        {&P_c7_4, 121, false, 10.0},
    };

    std::cout << "{\n  \"results\": [\n";
    for (size_t i = 0; i < jobs.size(); ++i) {
        const auto& [ptr, C, eq, secs] = jobs[i];
        std::fprintf(stderr, "[IDel] q=%d n=%d nv=%d C=%d eq=%d secs=%.1f ...\n", ptr->q, ptr->n, ptr->nv, C, (int)eq, secs);
        auto r = run_idel_sa(*ptr, C, eq, secs);
        std::fprintf(stderr, "  -> found=%d viol=%.6f min_hat=%.6f sum=%d moves=%llu time=%.2fs\n",
                     (int)r.found, r.best_viol, r.best_min_hat, r.best_sum, (unsigned long long)r.total_moves, r.elapsed_s);
        print_result_json(r, i + 1 < jobs.size());
    }
    std::cout << "  ]\n}\n";
    return 0;
}
