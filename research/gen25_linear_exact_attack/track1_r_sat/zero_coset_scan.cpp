// Exact 625-bit Meet-in-the-Middle Zero-Coset Counter & Dumper for Arbitrary (14,4) and (15,4) Codes over F_7
// CPU-only C++17 + OpenMP (14 threads).
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>
#include <vector>

static constexpr int N_C = 625;    // 5^4
static constexpr int N_WORDS = 10; // ceil(625 / 64)

struct Mask625 {
    uint64_t w[N_WORDS];
};

static inline bool is_alive(int x) {
    return (x != 3 && x != 4);
}

static uint64_t scan_zero_cosets(int n, const int* P_flat, int n_threads, int max_dump,
                                 std::vector<std::pair<int, int>>& out_pairs) {
    const int k = n - 4; // 10 or 11
    const int nL = 5;
    const int nR = k - nL; // 5 or 6
    const int szL = 16807; // 7^5
    int szR = 1;
    for (int i = 0; i < nR; ++i) szR *= 7;

    const int alive5[5] = {0, 1, 2, 5, 6};
    int cPL[N_C][5];
    int cPR[N_C][6];
    int idx = 0;
    for (int a0 : alive5)
      for (int a1 : alive5)
        for (int a2 : alive5)
          for (int a3 : alive5) {
              int c[4] = {a0, a1, a2, a3};
              for (int j = 0; j < nL; ++j) {
                  int s = 0;
                  for (int r = 0; r < 4; ++r) s += c[r] * P_flat[r * k + j];
                  cPL[idx][j] = s % 7;
              }
              for (int j = 0; j < nR; ++j) {
                  int s = 0;
                  for (int r = 0; r < 4; ++r) s += c[r] * P_flat[r * k + (nL + j)];
                  cPR[idx][j] = s % 7;
              }
              ++idx;
          }

    std::vector<Mask625> ML(szL);
    std::vector<Mask625> MR(szR);

    #pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int v = 0; v < szL; ++v) {
        int dig[5];
        int tmp = v;
        for (int j = nL - 1; j >= 0; --j) { dig[j] = tmp % 7; tmp /= 7; }
        Mask625 m;
        std::memset(&m, 0, sizeof(m));
        for (int ci = 0; ci < N_C; ++ci) {
            bool ok = true;
            for (int j = 0; j < nL; ++j) {
                int s = dig[j] + cPL[ci][j];
                if (s >= 7) s -= 7;
                if (!is_alive(s)) { ok = false; break; }
            }
            if (ok) m.w[ci >> 6] |= (uint64_t(1) << (ci & 63));
        }
        ML[v] = m;
    }

    #pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int v = 0; v < szR; ++v) {
        int dig[6];
        int tmp = v;
        for (int j = nR - 1; j >= 0; --j) { dig[j] = tmp % 7; tmp /= 7; }
        Mask625 m;
        std::memset(&m, 0, sizeof(m));
        for (int ci = 0; ci < N_C; ++ci) {
            bool ok = true;
            for (int j = 0; j < nR; ++j) {
                int s = dig[j] + cPR[ci][j];
                if (s >= 7) s -= 7;
                if (!is_alive(s)) { ok = false; break; }
            }
            if (ok) m.w[ci >> 6] |= (uint64_t(1) << (ci & 63));
        }
        MR[v] = m;
    }

    uint64_t total_zero = 0;
    std::vector<std::vector<std::pair<int, int>>> tls(n_threads);

    #pragma omp parallel num_threads(n_threads) reduction(+:total_zero)
    {
        int tid = omp_get_thread_num();
        auto& loc_vec = tls[tid];
        uint64_t loc = 0;
        #pragma omp for schedule(dynamic, 64)
        for (int vl = 0; vl < szL; ++vl) {
            const Mask625& ml = ML[vl];
            const uint64_t l0 = ml.w[0], l1 = ml.w[1], l2 = ml.w[2], l3 = ml.w[3], l4 = ml.w[4];
            const uint64_t l5 = ml.w[5], l6 = ml.w[6], l7 = ml.w[7], l8 = ml.w[8], l9 = ml.w[9];
            for (int vr = 0; vr < szR; ++vr) {
                const Mask625& mr = MR[vr];
                if ((l0 & mr.w[0]) | (l1 & mr.w[1])) continue;
                if ((l2 & mr.w[2]) | (l3 & mr.w[3]) | (l4 & mr.w[4])) continue;
                if ((l5 & mr.w[5]) | (l6 & mr.w[6]) | (l7 & mr.w[7]) | (l8 & mr.w[8]) | (l9 & mr.w[9])) continue;
                ++loc;
                if (max_dump > 0 && static_cast<int>(loc_vec.size()) < max_dump) {
                    loc_vec.emplace_back(vl, vr);
                }
            }
        }
        total_zero += loc;
    }

    out_pairs.clear();
    if (max_dump > 0 && total_zero <= static_cast<uint64_t>(max_dump)) {
        out_pairs.reserve(static_cast<size_t>(total_zero));
        for (int t = 0; t < n_threads; ++t) {
            out_pairs.insert(out_pairs.end(), tls[t].begin(), tls[t].end());
        }
    }
    return total_zero;
}

int main(int argc, char** argv) {
    // Usage: zero_coset_scan [n_threads] [max_dump]
    // Reads from stdin: "n p_00 ... p_{3, n-5}"
    // Outputs: "|Z(H)| n_dumped" followed by n_dumped lines of "vl vr" if max_dump > 0
    int n_threads = (argc >= 2) ? std::atoi(argv[1]) : 14;
    int max_dump = (argc >= 3) ? std::atoi(argv[2]) : 0;
    int n;
    while (std::scanf("%d", &n) == 1) {
        int k = n - 4;
        std::vector<int> P(4 * k);
        for (int i = 0; i < 4 * k; ++i) {
            if (std::scanf("%d", &P[i]) != 1) return 1;
            P[i] = ((P[i] % 7) + 7) % 7;
        }
        std::vector<std::pair<int, int>> pairs;
        uint64_t z = scan_zero_cosets(n, P.data(), n_threads, max_dump, pairs);
        if (max_dump == 0) {
            std::printf("%llu\n", static_cast<unsigned long long>(z));
        } else {
            std::printf("%llu %zu\n", static_cast<unsigned long long>(z), pairs.size());
            for (const auto& pr : pairs) {
                std::printf("%d %d\n", pr.first, pr.second);
            }
        }
        std::fflush(stdout);
    }
    return 0;
}
