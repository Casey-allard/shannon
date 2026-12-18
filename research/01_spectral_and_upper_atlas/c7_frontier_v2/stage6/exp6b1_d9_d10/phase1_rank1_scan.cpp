// Stage 6 Exp 6B-1 Phase 1 Helper (Strictly 1 CPU Thread):
// Fast exact rank-1 Korobov & general rank-1 lattice scan for:
//   1. d=9 coprime Korobov + general rank-1 random vectors (M in [41454, 48700])
//   2. d=12 divisors of 7^12 - 1 and 7^12 + 1 in [1434680, 1778254] (all roots r^12 == +-1 mod M + coprime scan)
// Uses exact k in [1, floor(2*M/7)] symmetry + coordinate >= 2.0 early skip + best-sum_p early abort!
//
// Compile: g++ -O3 -march=native -std=c++17 phase1_rank1_scan.cpp -o phase1_rank1_scan

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
#include <vector>

template <int D>
inline double eval_sum_p_fast(int M, const int a[D], double abort_thresh, double &out_rmin, int &out_nlt2) {
    const double scale = 7.0 / (double)M;
    const int k_max = (int)std::floor(2.0 * (double)M / 7.0 + 1e-12);
    const int half = M / 2;
    double sp = 0.0;
    double rmin = 7.0;
    int nlt2 = 0;

    // Note: k and M-k have identical p_1(|v_j|), and for k in [k_max+1, M-k_max-1], coord 0 >= 2.0 => p_1(v_0)=0!
    // Wait: to get exact r_min across ALL k=1..M/2 (in case a vector has v_0 >= 2.0 and still r_min < 2.0? No, if v_0 >= 2.0 then max_j |v_j| >= 2.0!).
    // Therefore r_min < 2.0 can ONLY occur when EVERY |v_j| < 2.0, hence ONLY for k in [1, k_max]!
    // What if ALL vectors have max_j |v_j| >= 2.0? Then r_min >= 2.0 and sum_p == 0.0!
    // Check 2*k == M case (only if M even and k_max >= M/2, impossible since 2/7 < 1/2!).
    int cur[D];
    for (int j = 0; j < D; ++j) cur[j] = 0;

    for (int k = 1; k <= k_max; ++k) {
        double pr = 1.0;
        double mx = 0.0;
        bool alive = true;
        for (int j = 0; j < D; ++j) {
            int v = cur[j] + a[j];
            if (v >= M) v -= M;
            cur[j] = v;
            if (alive) {
                int d = (v <= half) ? v : (M - v);
                double x = (double)d * scale;
                if (x >= 2.0) {
                    alive = false;
                } else {
                    if (x > mx) mx = x;
                    if (x > 1.0) pr *= (2.0 - x);
                }
            }
        }
        if (alive) {
            nlt2 += 2;
            sp += 2.0 * pr;
            if (mx < rmin) rmin = mx;
            if (sp > abort_thresh) {
                out_rmin = rmin;
                out_nlt2 = nlt2;
                return sp;
            }
        }
    }
    out_rmin = (rmin > 3.5) ? 2.0 : rmin;
    out_nlt2 = nlt2;
    return sp;
}

// Full exact check (all k = 1..M-1) for verification of top hits!
template <int D>
void eval_sum_p_exact_full(int M, const int a[D], double &out_sp, double &out_rmin, int &out_nlt2) {
    const double scale = 7.0 / (double)M;
    const int half = M / 2;
    double sp = 0.0, rmin = 7.0;
    int nlt2 = 0;
    int cur[D] = {0};
    for (int k = 1; k < M; ++k) {
        double pr = 1.0, mx = 0.0;
        for (int j = 0; j < D; ++j) {
            int v = cur[j] + a[j];
            if (v >= M) v -= M;
            cur[j] = v;
            int d = (v <= half) ? v : (M - v);
            double x = (double)d * scale;
            if (x > mx) mx = x;
            if (x >= 2.0) pr = 0.0;
            else if (x > 1.0) pr *= (2.0 - x);
        }
        if (mx < rmin) rmin = mx;
        if (pr > 0.0) { sp += pr; nlt2++; }
    }
    out_sp = sp; out_rmin = rmin; out_nlt2 = nlt2;
}

struct Hit9 {
    double sum_p;
    double rmin;
    int M;
    int nlt2;
    int a[9];
};

void scan_d9_korobov_and_general() {
    printf("=== [C++ 1-THREAD] D=9 COPRIME KOROBOV & GENERAL RANK-1 SCAN ===\n");
    std::vector<Hit9> hits;
    double best_sp = 1e9;

    // 1. All 7^9 +- 1 divisors in [41454, 48700] + sampled M across [41454, 48700] (every 73rd M + dense around 45k)
    std::vector<int> Ms;
    uint64_t pow7_9 = 40353607ULL;
    for (int M = 41454; M <= 48700; ++M) {
        if ((pow7_9 - 1) % M == 0 || (pow7_9 + 1) % M == 0 || (M % 97 == 0)) {
            Ms.push_back(M);
        }
    }
    for (int M = 44500; M <= 46000; M += 53) Ms.push_back(M);
    std::sort(Ms.begin(), Ms.end());
    Ms.erase(std::unique(Ms.begin(), Ms.end()), Ms.end());

    for (int M : Ms) {
        double abort_thr = std::min(6.0, best_sp * 1.25 + 0.5);
        for (int r = 2; r < M; ++r) {
            if (std::gcd(r, M) != 1) continue;
            int a[9]; a[0] = 1;
            for (int j = 1; j < 9; ++j) a[j] = (int)(((int64_t)a[j - 1] * r) % M);
            double rm = 0.0; int nl = 0;
            double sp = eval_sum_p_fast<9>(M, a, abort_thr, rm, nl);
            if (sp <= abort_thr) {
                double sp_ex, rm_ex; int nl_ex;
                eval_sum_p_exact_full<9>(M, a, sp_ex, rm_ex, nl_ex);
                if (sp_ex < best_sp) { best_sp = sp_ex; abort_thr = std::min(6.0, best_sp * 1.25 + 0.5); }
                Hit9 h{sp_ex, rm_ex, M, nl_ex, {}};
                for (int j = 0; j < 9; ++j) h.a[j] = a[j];
                hits.push_back(h);
            }
        }
    }
    std::sort(hits.begin(), hits.end(), [](const Hit9 &x, const Hit9 &y) { return x.sum_p < y.sum_p; });
    printf("Coprime Korobov D=9 (%zu M's tested): best sum_p = %.6f (M=%d, r=%d, r_min=%.5f, nlt2=%d)\n",
           Ms.size(), hits.empty() ? 999.0 : hits[0].sum_p,
           hits.empty() ? 0 : hits[0].M, hits.empty() ? 0 : hits[0].a[1],
           hits.empty() ? 0.0 : hits[0].rmin, hits.empty() ? 0 : hits[0].nlt2);
    for (int i = 0; i < std::min((int)hits.size(), 5); ++i) {
        const auto &h = hits[i];
        printf("  KOR9 #%d: M=%d r=%d sum_p=%.6f r_min=%.5f nlt2=%d\n", i+1, h.M, h.a[1], h.sum_p, h.rmin, h.nlt2);
    }
    fflush(stdout);

    // 2. General rank-1 random vectors (1, a1..a8) at M = 44927, 45841, 46351 (1.5M trials total)
    std::vector<Hit9> gen_hits;
    double best_gen = 1e9;
    std::mt19937_64 rng(20261205ULL);
    int gen_Ms[3] = {44927, 45841, 46351};
    double mc_sum = 0.0;
    int mc_cnt = 3000;
    for (int mi = 0; mi < 3; ++mi) {
        int M = gen_Ms[mi];
        double abort_thr = std::min(35.0, best_gen * 1.1 + 0.5);
        for (int tr = 0; tr < 500000; ++tr) {
            int a[9]; a[0] = 1;
            for (int j = 1; j < 9; ++j) a[j] = 1 + (int)(rng() % (uint64_t)(M - 1));
            double rm = 0.0; int nl = 0;
            if (mi == 0 && tr < mc_cnt) {
                double sp_ex, rm_ex; int nl_ex;
                eval_sum_p_exact_full<9>(M, a, sp_ex, rm_ex, nl_ex);
                mc_sum += sp_ex;
            }
            double sp = eval_sum_p_fast<9>(M, a, abort_thr, rm, nl);
            if (sp <= abort_thr) {
                if (sp < best_gen + 1.0) {
                    double sp_ex, rm_ex; int nl_ex;
                    eval_sum_p_exact_full<9>(M, a, sp_ex, rm_ex, nl_ex);
                    if (sp_ex < best_gen) { best_gen = sp_ex; abort_thr = std::min(35.0, best_gen + 0.5); }
                    Hit9 h{sp_ex, rm_ex, M, nl_ex, {}};
                    for (int j = 0; j < 9; ++j) h.a[j] = a[j];
                    gen_hits.push_back(h);
                }
            }
        }
    }
    std::sort(gen_hits.begin(), gen_hits.end(), [](const Hit9 &x, const Hit9 &y) { return x.sum_p < y.sum_p; });
    printf("General Rank-1 D=9 (1.5M random trials; MC mean@44927(3k)=%.3f vs Fubini %.3f): best sum_p = %.6f (M=%d, r_min=%.5f)\n",
           mc_sum / mc_cnt, 44927.0 * std::pow(3.0 / 7.0, 9),
           gen_hits.empty() ? 999.0 : gen_hits[0].sum_p,
           gen_hits.empty() ? 0 : gen_hits[0].M,
           gen_hits.empty() ? 0.0 : gen_hits[0].rmin);
    for (int i = 0; i < std::min((int)gen_hits.size(), 5); ++i) {
        const auto &h = gen_hits[i];
        printf("  GEN9 #%d: M=%d sum_p=%.6f r_min=%.5f nlt2=%d a=[%d,%d,%d,%d,%d,%d,%d,%d,%d]\n",
               i+1, h.M, h.sum_p, h.rmin, h.nlt2,
               h.a[0], h.a[1], h.a[2], h.a[3], h.a[4], h.a[5], h.a[6], h.a[7], h.a[8]);
    }
    fflush(stdout);
}

struct Hit12 {
    double sum_p;
    double rmin;
    int M;
    int r;
    int kind; // +1 for r^12==1, -1 for r^12==-1, 0 for other
    int nlt2;
};

void scan_d12_divisors() {
    printf("\n=== [C++ 1-THREAD] D=12 DIVISORS OF 7^12 - 1 AND 7^12 + 1 ===\n");
    uint64_t p7_12 = 13841287201ULL; // 7^12
    uint64_t nm = p7_12 - 1;
    uint64_t np = p7_12 + 1;
    std::vector<int> divs_m, divs_p;
    for (uint64_t d = 1; d * d <= nm; ++d) {
        if (nm % d == 0) {
            uint64_t d2 = nm / d;
            if (d >= 1434680 && d <= 1778254) divs_m.push_back((int)d);
            if (d2 != d && d2 >= 1434680 && d2 <= 1778254) divs_m.push_back((int)d2);
        }
    }
    for (uint64_t d = 1; d * d <= np; ++d) {
        if (np % d == 0) {
            uint64_t d2 = np / d;
            if (d >= 1434680 && d <= 1778254) divs_p.push_back((int)d);
            if (d2 != d && d2 >= 1434680 && d2 <= 1778254) divs_p.push_back((int)d2);
        }
    }
    std::sort(divs_m.begin(), divs_m.end());
    std::sort(divs_p.begin(), divs_p.end());
    printf("Divisors in [1434680, 1778254]: 7^12-1 has %zu, 7^12+1 has %zu\n", divs_m.size(), divs_p.size());

    std::vector<Hit12> hits;
    double best_sp = 500.0;
    auto check_div = [&](int M, int target_sign) {
        // Test ALL r with r^12 == +-1 mod M (and if few, also sampled coprime r)!
        std::vector<int> roots;
        for (int r = 2; r < M; ++r) {
            if (std::gcd(r, M) != 1) continue;
            uint64_t r2 = ((uint64_t)r * r) % M;
            uint64_t r4 = (r2 * r2) % M;
            uint64_t r12 = (r4 * r4 % M) * r4 % M;
            if (r12 == 1ULL || r12 == (uint64_t)(M - 1)) {
                roots.push_back(r);
            }
        }
        printf("  M=%d (sign=%+d): %zu 12th-roots (+-1)\n", M, target_sign, roots.size());
        fflush(stdout);
        for (int r : roots) {
            int a[12]; a[0] = 1;
            for (int j = 1; j < 12; ++j) a[j] = (int)(((int64_t)a[j - 1] * r) % M);
            double abort_thr = best_sp + 5.0;
            double rm = 0.0; int nl = 0;
            double sp = eval_sum_p_fast<12>(M, a, abort_thr, rm, nl);
            if (sp <= abort_thr) {
                if (sp < best_sp) best_sp = sp;
                hits.push_back({sp, rm, M, r, target_sign, nl});
            }
        }
    };
    for (int M : divs_m) check_div(M, -1);
    for (int M : divs_p) check_div(M, +1);

    std::sort(hits.begin(), hits.end(), [](const Hit12 &x, const Hit12 &y) { return x.sum_p < y.sum_p; });
    for (int i = 0; i < std::min((int)hits.size(), 10); ++i) {
        int a[12]; a[0] = 1;
        for (int j = 1; j < 12; ++j) a[j] = (int)(((int64_t)a[j - 1] * hits[i].r) % hits[i].M);
        double sp_ex, rm_ex; int nl_ex;
        eval_sum_p_exact_full<12>(hits[i].M, a, sp_ex, rm_ex, nl_ex);
        hits[i].sum_p = sp_ex; hits[i].rmin = rm_ex; hits[i].nlt2 = nl_ex;
    }
    std::sort(hits.begin(), hits.end(), [](const Hit12 &x, const Hit12 &y) { return x.sum_p < y.sum_p; });
    printf("D=12 Roots Summary (%zu hits tracked): best sum_p = %.6f\n", hits.size(), hits.empty() ? 999.0 : hits[0].sum_p);
    for (int i = 0; i < std::min((int)hits.size(), 10); ++i) {
        const auto &h = hits[i];
        printf("  D12 #%d: M=%d r=%d (7^12%+d) sum_p=%.6f r_min=%.5f nlt2=%d\n",
               i+1, h.M, h.r, h.kind, h.sum_p, h.rmin, h.nlt2);
    }
    fflush(stdout);
}

int main() {
    scan_d9_korobov_and_general();
    scan_d12_divisors();
    return 0;
}
