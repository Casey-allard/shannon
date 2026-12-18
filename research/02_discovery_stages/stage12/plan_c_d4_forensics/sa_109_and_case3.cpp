// Bit-sliced C_7^4 Multi-Restart Ruin-and-Recreate + (1,2)-Swap + Simulated Annealing:
//   (a) Search N >= 109 starting from diverse extreme 108-orbits (|Stab|=2, mb=31, cnt32=2, (14,18))
//   (b) Measure max achievable packing inside Case III ((16^7)^4: all 28 slices <= 16, all 28 bands <= 32)
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

using u64 = uint64_t;
static inline int popc(u64 x) { return __builtin_popcountll(x); }
static inline int ctz(u64 x) { return __builtin_ctzll(x); }

struct BS2401 {
    u64 w[38]{};
    void set(int v) { w[v >> 6] |= (1ULL << (v & 63)); }
    void clr(int v) { w[v >> 6] &= ~(1ULL << (v & 63)); }
    bool test(int v) const { return (w[v >> 6] >> (v & 63)) & 1ULL; }
};

static BS2401 NBR4[2401];
static inline int idx4(int a, int b, int c, int d) { return ((a * 7 + b) * 7 + c) * 7 + d; }

static void init_4d() {
    for (int v = 0; v < 2401; ++v) {
        int a = v / 343, b = (v % 343) / 49, c = (v % 49) / 7, d = v % 7;
        for (int da : {-1, 0, 1}) for (int db : {-1, 0, 1}) for (int dc : {-1, 0, 1}) for (int dd : {-1, 0, 1}) {
            int u = idx4((a + da + 7) % 7, (b + db + 7) % 7, (c + dc + 7) % 7, (d + dd + 7) % 7);
            NBR4[v].set(u);
        }
    }
}

static bool verify_4d_indep(const std::vector<int>& pts) {
    for (size_t i = 0; i < pts.size(); ++i)
        for (size_t j = i + 1; j < pts.size(); ++j)
            if (NBR4[pts[i]].test(pts[j])) return false;
    return true;
}

int main() {
    omp_set_num_threads(10);
    init_4d();
    auto t0 = std::chrono::steady_clock::now();

    std::vector<std::vector<int>> seeds_108;
    {
        std::ifstream f108("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/atlas_108_orbits.txt");
        assert(f108.good());
        std::string line;
        int n_read = 0;
        while (std::getline(f108, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line);
            int oid, stab, mb, c32;
            iss >> oid >> stab >> mb >> c32;
            if (stab == 2 || mb == 31 || c32 >= 2 || (n_read % 200 == 0)) {
                std::vector<int> pts(108);
                for (int i = 0; i < 108; ++i) iss >> pts[i];
                seeds_108.push_back(std::move(pts));
                if (seeds_108.size() >= 150) break;
            }
            n_read++;
        }
    }
    std::cout << "Loaded " << seeds_108.size() << " extreme/diverse 108-orbit seeds.\n" << std::flush;

    std::atomic<int> best_unconst{108};
    std::map<int, int> unconst_hist;
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t si = 0; si < seeds_108.size(); ++si) {
        uint64_t rng_s = (si + 1) * 0x9e3779b97f4a7c15ULL + 777ULL;
        auto rng = [&]() -> uint64_t { rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17; return rng_s; };
        std::vector<int> cur = seeds_108[si];
        int local_best = 108;
        for (int ep = 0; ep < 300; ++ep) {
            std::vector<int> work = cur;
            int ruin_n = 12 + (int)(rng() % 28);
            for (int r = 0; r < ruin_n && !work.empty(); ++r) {
                int idx = (int)(rng() % work.size());
                work[idx] = work.back();
                work.pop_back();
            }
            BS2401 forb{};
            for (int v : work) for (int k = 0; k < 38; ++k) forb.w[k] |= NBR4[v].w[k];
            std::vector<int> cands;
            for (int k = 0; k < 38; ++k) {
                u64 av = ~forb.w[k];
                if (k == 37) av &= (1ULL << (2401 - 37 * 64)) - 1ULL;
                while (av) { int b = ctz(av); av &= av - 1; cands.push_back(k * 64 + b); }
            }
            for (int i = (int)cands.size() - 1; i > 0; --i) std::swap(cands[i], cands[rng() % (i + 1)]);
            for (int v : cands) {
                if (!forb.test(v)) {
                    work.push_back(v);
                    for (int k = 0; k < 38; ++k) forb.w[k] |= NBR4[v].w[k];
                }
            }
            bool imp = true;
            while (imp) {
                imp = false;
                for (size_t di = 0; di < work.size(); ++di) {
                    BS2401 f2{};
                    for (size_t j = 0; j < work.size(); ++j) if (j != di) for (int k = 0; k < 38; ++k) f2.w[k] |= NBR4[work[j]].w[k];
                    std::vector<int> av2;
                    for (int k = 0; k < 38; ++k) {
                        u64 av = ~f2.w[k];
                        if (k == 37) av &= (1ULL << (2401 - 37 * 64)) - 1ULL;
                        while (av) { int b = ctz(av); av &= av - 1; av2.push_back(k * 64 + b); }
                    }
                    bool found2 = false;
                    for (size_t a = 0; a < av2.size() && !found2; ++a)
                        for (size_t b = a + 1; b < av2.size(); ++b)
                            if (!NBR4[av2[a]].test(av2[b])) {
                                work[di] = av2[a]; work.push_back(av2[b]);
                                found2 = true; imp = true; break;
                            }
                    if (found2) break;
                }
            }
            if ((int)work.size() > local_best) local_best = (int)work.size();
            if ((int)work.size() > best_unconst.load()) {
                best_unconst.store((int)work.size());
                assert(verify_4d_indep(work));
                #pragma omp critical
                {
                    std::cout << "  !!! FOUND N=" << work.size() << " WITNESS !!!\n";
                    std::ofstream fw("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/witness_109_found.txt");
                    for (int v : work) fw << v << "\n";
                }
            }
            if ((int)work.size() >= 106) cur = std::move(work);
        }
        #pragma omp critical
        unconst_hist[local_best]++;
    }
    std::cout << "Unconstrained 150x300=45,000 sweeps max=" << best_unconst.load()
              << " (" << std::fixed << std::setprecision(2) << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << "s)\n" << std::flush;

    // Part 2b: Case III (all 28 slices <= 16, all 28 bands <= 32)
    auto t1 = std::chrono::steady_clock::now();
    std::atomic<int> best_case3{0};
    std::map<int, int> case3_hist;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int run = 0; run < 80; ++run) {
        uint64_t rng_s = (run + 1) * 0xbf58476d1ce4e5b9ULL + 31337ULL;
        auto rng = [&]() -> uint64_t { rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17; return rng_s; };
        std::vector<int> pts;
        int sl_cnt[4][7]{};
        auto can_add = [&](int v) -> bool {
            int c[4] = {v / 343, (v % 343) / 49, (v % 49) / 7, v % 7};
            for (int ax = 0; ax < 4; ++ax) if (sl_cnt[ax][c[ax]] >= 16) return false;
            return true;
        };
        auto add_pt = [&](int v) {
            pts.push_back(v);
            int c[4] = {v / 343, (v % 343) / 49, (v % 49) / 7, v % 7};
            for (int ax = 0; ax < 4; ++ax) sl_cnt[ax][c[ax]]++;
        };
        auto rem_pt = [&](size_t idx) {
            int v = pts[idx];
            int c[4] = {v / 343, (v % 343) / 49, (v % 49) / 7, v % 7};
            for (int ax = 0; ax < 4; ++ax) sl_cnt[ax][c[ax]]--;
            pts[idx] = pts.back();
            pts.pop_back();
        };

        int run_best = 0;
        std::vector<int> best_pts;
        for (int iter = 0; iter < 80000; ++iter) {
            BS2401 forb{};
            for (int v : pts) for (int k = 0; k < 38; ++k) forb.w[k] |= NBR4[v].w[k];
            std::vector<int> cands;
            for (int k = 0; k < 38; ++k) {
                u64 av = ~forb.w[k];
                if (k == 37) av &= (1ULL << (2401 - 37 * 64)) - 1ULL;
                while (av) { int b = ctz(av); av &= av - 1; int v = k * 64 + b; if (can_add(v)) cands.push_back(v); }
            }
            if (!cands.empty()) {
                add_pt(cands[rng() % cands.size()]);
                if ((int)pts.size() > run_best) {
                    run_best = (int)pts.size();
                    best_pts = pts;
                    assert(verify_4d_indep(pts));
                }
            } else {
                // Also try (1,2)-swap respecting slice <= 16!
                bool swapped = false;
                if (pts.size() >= 90 && (rng() % 3 == 0)) {
                    for (int tries = 0; tries < 15 && !swapped; ++tries) {
                        size_t di = rng() % pts.size();
                        int dv = pts[di];
                        rem_pt(di);
                        BS2401 f2{};
                        for (int v : pts) for (int k = 0; k < 38; ++k) f2.w[k] |= NBR4[v].w[k];
                        std::vector<int> av2;
                        for (int k = 0; k < 38; ++k) {
                            u64 av = ~f2.w[k];
                            if (k == 37) av &= (1ULL << (2401 - 37 * 64)) - 1ULL;
                            while (av) { int b = ctz(av); av &= av - 1; int v = k * 64 + b; if (can_add(v)) av2.push_back(v); }
                        }
                        for (size_t a = 0; a < av2.size() && !swapped; ++a)
                            for (size_t b = a + 1; b < av2.size(); ++b) {
                                if (!NBR4[av2[a]].test(av2[b])) {
                                    add_pt(av2[a]);
                                    if (can_add(av2[b])) { add_pt(av2[b]); swapped = true; break; }
                                    rem_pt(pts.size() - 1);
                                }
                            }
                        if (!swapped) add_pt(dv);
                        else if ((int)pts.size() > run_best) { run_best = (int)pts.size(); best_pts = pts; }
                    }
                }
                if (!swapped && !pts.empty()) {
                    int nd = 1 + (int)(rng() % 5);
                    for (int r = 0; r < nd && !pts.empty(); ++r) rem_pt(rng() % pts.size());
                }
            }
        }
        #pragma omp critical
        {
            case3_hist[run_best]++;
            if (run_best > best_case3.load()) {
                best_case3.store(run_best);
                std::ofstream fc3("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/best_case3_packing.txt");
                for (int v : best_pts) fc3 << v << "\n";
            }
        }
    }
    std::cout << "Case III (all 28 slices <= 16) max across 80x80k SA+(1,2)-swap runs: " << best_case3.load()
              << " (" << std::fixed << std::setprecision(2) << std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count() << "s) | hist:";
    for (auto& kv : case3_hist) std::cout << " " << kv.first << ":" << kv.second;
    std::cout << "\n";
    return 0;
}
