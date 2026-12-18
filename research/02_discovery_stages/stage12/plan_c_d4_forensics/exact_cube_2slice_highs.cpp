// Exact MAX_CUBE_2SLICE_EXACT[364][1024] in C_7^3 via HiGHS MILP (dlopen libhighs.so.1)
// Computes exact max |S_0| + ... + |S_6| in C_7^3 given S_0 = A, S_1 = B (A | B = U, A & B = 0).
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <dlfcn.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

using u64 = uint64_t;
static constexpr u64 ALL49 = (1ULL << 49) - 1ULL;
static inline int popc(u64 x) { return __builtin_popcountll(x); }
static inline int ctz(u64 x) { return __builtin_ctzll(x); }

static std::array<u64, 49> CLOSED_NBR49;
static void init_graph() {
    for (int r = 0; r < 7; ++r) {
        for (int c = 0; c < 7; ++c) {
            u64 m = 0;
            for (int dr : {-1, 0, 1}) {
                for (int dc : {-1, 0, 1}) {
                    m |= (1ULL << (((r + dr + 7) % 7) * 7 + ((c + dc + 7) % 7)));
                }
            }
            CLOSED_NBR49[r * 7 + c] = m;
        }
    }
}

static inline u64 closed_nbr49(u64 x) {
    u64 out = 0;
    while (x) {
        int v = ctz(x);
        x &= x - 1;
        out |= CLOSED_NBR49[v];
    }
    return out;
}

static inline bool is_indep_49(u64 s) {
    u64 t = s;
    while (t) {
        int v = ctz(t);
        t &= t - 1;
        if ((CLOSED_NBR49[v] & ~(1ULL << v)) & s) return false;
    }
    return true;
}

static bool is_indep_7slices(const std::array<u64, 7>& sl) {
    for (int z = 0; z < 7; ++z) {
        if (!is_indep_49(sl[z])) return false;
        int zn = (z + 1) % 7;
        if (closed_nbr49(sl[z]) & sl[zn]) return false;
    }
    return true;
}

struct HighsAPI {
    void* handle = nullptr;
    void* (*create)() = nullptr;
    void (*destroy)(void*) = nullptr;
    int (*setBool)(void*, const char*, int) = nullptr;
    int (*setInt)(void*, const char*, int) = nullptr;
    int (*setDouble)(void*, const char*, double) = nullptr;
    int (*setStr)(void*, const char*, const char*) = nullptr;
    int (*passLp)(void*, int, int, int, int, int, double,
                  const double*, const double*, const double*,
                  const double*, const double*,
                  const int*, const int*, const double*) = nullptr;
    int (*changeIntRange)(void*, int, int, const int*) = nullptr;
    int (*run)(void*) = nullptr;
    int (*getModelStatus)(void*) = nullptr;
    int (*getSolution)(void*, double*, double*, double*, double*) = nullptr;

    void init(const char* so_path) {
        handle = dlopen(so_path, RTLD_NOW | RTLD_LOCAL);
        if (!handle) {
            std::cerr << "dlopen failed: " << dlerror() << "\n";
            std::exit(1);
        }
        create = (void*(*)())dlsym(handle, "Highs_create");
        destroy = (void(*)(void*))dlsym(handle, "Highs_destroy");
        setBool = (int(*)(void*, const char*, int))dlsym(handle, "Highs_setBoolOptionValue");
        setInt = (int(*)(void*, const char*, int))dlsym(handle, "Highs_setIntOptionValue");
        setDouble = (int(*)(void*, const char*, double))dlsym(handle, "Highs_setDoubleOptionValue");
        setStr = (int(*)(void*, const char*, const char*))dlsym(handle, "Highs_setStringOptionValue");
        passLp = (int(*)(void*, int, int, int, int, int, double,
                         const double*, const double*, const double*,
                         const double*, const double*,
                         const int*, const int*, const double*))dlsym(handle, "Highs_passLp");
        changeIntRange = (int(*)(void*, int, int, const int*))dlsym(handle, "Highs_changeColsIntegralityByRange");
        run = (int(*)(void*))dlsym(handle, "Highs_run");
        getModelStatus = (int(*)(void*))dlsym(handle, "Highs_getModelStatus");
        getSolution = (int(*)(void*, double*, double*, double*, double*))dlsym(handle, "Highs_getSolution");
        assert(create && destroy && setBool && setInt && setDouble && setStr &&
               passLp && changeIntRange && run && getModelStatus && getSolution);
    }
};
static HighsAPI g_highs;

struct HighsWorker {
    void* h = nullptr;
    std::vector<double> col_cost, col_lo, col_hi, row_lo, row_hi, a_val, cv;
    std::vector<int> a_start, a_idx, integ;
    // Fixed lookup: for each slice z in 0..4 (mapping to C7 slice z+2) and v in 0..48,
    // list the rows it participates in (4 box-cliques in slice-pair [z-1, z] if z>0,
    // 4 box-cliques in slice-pair [z, z+1] if z<4, plus up to 2 slice-band sum rows).
    std::array<std::vector<int>, 5 * 49> v_rows;

    HighsWorker() {
        for (int z = 0; z < 5; ++z) {
            for (int v = 0; v < 49; ++v) {
                int r = v / 7, c = v % 7;
                auto& rows = v_rows[z * 49 + v];
                // Box cliques in pair (z-1, z)
                if (z > 0) {
                    int bbase = (z - 1) * 49;
                    for (int dr : {0, 6}) {
                        for (int dc : {0, 6}) {
                            int r0 = (r + dr) % 7, c0 = (c + dc) % 7;
                            rows.push_back(bbase + r0 * 7 + c0);
                        }
                    }
                }
                // Box cliques in pair (z, z+1)
                if (z < 4) {
                    int bbase = z * 49;
                    for (int dr : {0, 6}) {
                        for (int dc : {0, 6}) {
                            int r0 = (r + dr) % 7, c0 = (c + dc) % 7;
                            rows.push_back(bbase + r0 * 7 + c0);
                        }
                    }
                }
                // Band rows (196..201):
                // 196: s2 <= 10 - pB
                // 197: s2 + s3 <= 10
                // 198: s3 + s4 <= 10
                // 199: s4 + s5 <= 10
                // 200: s5 + s6 <= 10
                // 201: s6 <= 10 - pA
                if (z == 0) { rows.push_back(196); rows.push_back(197); }
                else if (z == 1) { rows.push_back(197); rows.push_back(198); }
                else if (z == 2) { rows.push_back(198); rows.push_back(199); }
                else if (z == 3) { rows.push_back(199); rows.push_back(200); }
                else { rows.push_back(200); rows.push_back(201); }
            }
        }
    }

    ~HighsWorker() {
        if (h && g_highs.destroy) { g_highs.destroy(h); h = nullptr; }
    }

    void ensure() {
        if (!h) {
            h = g_highs.create();
            assert(h != nullptr);
            g_highs.setBool(h, "output_flag", 0);
            g_highs.setInt(h, "threads", 1);
            g_highs.setStr(h, "parallel", "off");
            g_highs.setDouble(h, "mip_rel_gap", 0.0);
            g_highs.setDouble(h, "mip_abs_gap", 1e-6);
            g_highs.setDouble(h, "mip_feasibility_tolerance", 1e-7);
        }
    }

    int solve_max_rem(u64 A, u64 B, u64 av2, u64 av6, std::array<u64, 7>& out_sl) {
        ensure();
        int pA = popc(A), pB = popc(B);
        std::array<u64, 5> av = {av2, ALL49, ALL49, ALL49, av6};
        std::vector<int> col_zv;
        col_zv.reserve(245);
        for (int z = 0; z < 5; ++z) {
            u64 m = av[z];
            while (m) {
                int v = ctz(m);
                m &= m - 1;
                col_zv.push_back(z * 49 + v);
            }
        }
        int nc = (int)col_zv.size();
        int nr = 202;
        if (nc == 0) {
            out_sl = {A, B, 0, 0, 0, 0, 0};
            return 0;
        }
        col_cost.assign(nc, 1.0);
        col_lo.assign(nc, 0.0);
        col_hi.assign(nc, 1.0);
        integ.assign(nc, 1);

        row_lo.assign(nr, -1e30);
        row_hi.assign(nr, 1.0);
        row_hi[196] = 10.0 - pB;
        row_hi[197] = 10.0;
        row_hi[198] = 10.0;
        row_hi[199] = 10.0;
        row_hi[200] = 10.0;
        row_hi[201] = 10.0 - pA;

        a_start.resize(nc);
        a_idx.clear();
        a_val.clear();
        for (int ci = 0; ci < nc; ++ci) {
            a_start[ci] = (int)a_idx.size();
            for (int r : v_rows[col_zv[ci]]) {
                a_idx.push_back(r);
                a_val.push_back(1.0);
            }
        }
        int nnz = (int)a_idx.size();

        int rc1 = g_highs.passLp(h, nc, nr, nnz, 1 /*colwise*/, -1 /*max*/, 0.0,
                                 col_cost.data(), col_lo.data(), col_hi.data(),
                                 row_lo.data(), row_hi.data(),
                                 a_start.data(), a_idx.data(), a_val.data());
        int rc2 = g_highs.changeIntRange(h, 0, nc - 1, integ.data());
        int rc3 = g_highs.run(h);
        int st = g_highs.getModelStatus(h);
        assert(rc1 == 0 && rc2 == 0 && rc3 == 0);
        assert(st == 7); // kOptimal

        cv.resize(nc);
        g_highs.getSolution(h, cv.data(), nullptr, nullptr, nullptr);
        out_sl = {A, B, 0, 0, 0, 0, 0};
        int sum = 0;
        for (int ci = 0; ci < nc; ++ci) {
            int val = (int)std::llround(cv[ci]);
            assert(std::abs(cv[ci] - val) < 1e-4);
            assert(val == 0 || val == 1);
            if (val == 1) {
                int zv = col_zv[ci];
                int z = zv / 49, v = zv % 49;
                out_sl[z + 2] |= (1ULL << v);
                sum++;
            }
        }
        assert(is_indep_7slices(out_sl));
        return sum;
    }
};
static thread_local HighsWorker t_worker;

int main() {
    omp_set_num_threads(10);
    auto t0 = std::chrono::steady_clock::now();
    init_graph();
    g_highs.init("/home/callard/shannon/.venv/lib/python3.12/site-packages/ortools/.libs/libhighs.so.1");

    // AUT2 (392 automorphisms of C_7^2)
    std::array<std::array<uint8_t, 49>, 392> aut2_lut;
    int gi0 = 0;
    for (int sr : {1, 6}) for (int tr = 0; tr < 7; ++tr)
        for (int sc : {1, 6}) for (int tc = 0; tc < 7; ++tc)
            for (int sw : {0, 1}) {
                for (int v = 0; v < 49; ++v) {
                    int r1 = (sr * (v / 7) + tr) % 7, c1 = (sc * (v % 7) + tc) % 7;
                    if (sw) std::swap(r1, c1);
                    aut2_lut[gi0][v] = (uint8_t)(r1 * 7 + c1);
                }
                gi0++;
            }
    auto apply2_fast = [&](int gi, u64 m) -> u64 {
        u64 out = 0;
        while (m) {
            int v = ctz(m);
            m &= m - 1;
            out |= (1ULL << aut2_lut[gi][v]);
        }
        return out;
    };

    // Read 1,016 canonical 33-orbits of C_7^3
    std::vector<std::array<int, 33>> ref_pts(1016);
    {
        std::ifstream ifs("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt");
        assert(ifs.good());
        std::string line;
        int oid = 0;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            int id, stab, orb_sz;
            iss >> id >> stab >> orb_sz;
            assert(stab * orb_sz == 16464);
            int n = 0;
            for (int z = 0; z < 7; ++z) {
                u64 w = 0;
                iss >> std::hex >> w >> std::dec;
                while (w) {
                    int v = ctz(w);
                    w &= w - 1;
                    ref_pts[oid][n++] = z * 49 + v;
                }
            }
            assert(n == 33);
            oid++;
        }
        assert(oid == 1016);
    }

    std::map<u64, std::vector<u64>> dict_canon_map;
    for (int oid = 0; oid < 1016; ++oid) {
        for (int ax = 0; ax < 3; ++ax) {
            std::array<u64, 7> sl{};
            for (int i = 0; i < 33; ++i) {
                int v = ref_pts[oid][i];
                int c[3] = {v / 49, (v % 49) / 7, v % 7};
                sl[c[ax]] |= (1ULL << (c[(ax + 1) % 3] * 7 + c[(ax + 2) % 3]));
            }
            for (int t = 0; t < 7; ++t) {
                u64 A = sl[t], B = sl[(t + 1) % 7], U = A | B;
                u64 Ub = ~0ULL;
                for (int gi = 0; gi < 392; ++gi) Ub = std::min(Ub, apply2_fast(gi, U));
                auto& vec = dict_canon_map[Ub];
                for (int gi = 0; gi < 392; ++gi) {
                    if (apply2_fast(gi, U) == Ub) {
                        vec.push_back(apply2_fast(gi, A));
                        vec.push_back(apply2_fast(gi, B));
                    }
                }
            }
        }
    }
    assert(dict_canon_map.size() == 364);

    std::vector<u64> canon_U_list;
    std::vector<std::vector<uint16_t>> ac49_valid_loc(364);
    std::vector<int> canon_U_k(364);
    std::vector<std::array<int, 10>> canon_U_bits(364);
    for (auto& kv : dict_canon_map) {
        std::sort(kv.second.begin(), kv.second.end());
        kv.second.erase(std::unique(kv.second.begin(), kv.second.end()), kv.second.end());
        int uid = (int)canon_U_list.size();
        canon_U_list.push_back(kv.first);
        int k = 0;
        u64 u = kv.first;
        while (u) {
            canon_U_bits[uid][k++] = ctz(u);
            u &= u - 1;
        }
        canon_U_k[uid] = k;
        for (u64 m : kv.second) {
            uint16_t loc = 0;
            for (int i = 0; i < k; ++i) if ((m >> canon_U_bits[uid][i]) & 1ULL) loc |= (1 << i);
            ac49_valid_loc[uid].push_back(loc);
        }
    }

    // Build list of canonical non-33 tasks across all 364 U's
    struct Task { int uid, loc; u64 A, B; };
    std::vector<Task> tasks;
    std::vector<std::vector<int>> canon_loc_for(364);
    static uint8_t EXACT_MAX[364][1024];
    std::memset(EXACT_MAX, 0, sizeof(EXACT_MAX));

    for (int uid = 0; uid < 364; ++uid) {
        int k = canon_U_k[uid];
        u64 U = canon_U_list[uid];
        std::array<bool, 1024> is33{};
        for (uint16_t loc : ac49_valid_loc[uid]) is33[loc] = true;

        std::vector<int> stab_u;
        for (int gi = 0; gi < 392; ++gi) if (apply2_fast(gi, U) == U) stab_u.push_back(gi);

        canon_loc_for[uid].assign(1 << k, -1);
        for (int loc = 0; loc < (1 << k); ++loc) {
            if (is33[loc]) {
                EXACT_MAX[uid][loc] = 33;
                canon_loc_for[uid][loc] = loc;
                continue;
            }
            u64 A = 0;
            for (int i = 0; i < k; ++i) if ((loc >> i) & 1) A |= (1ULL << canon_U_bits[uid][i]);
            u64 B = U ^ A;
            int best_loc = loc;
            for (int gi : stab_u) {
                for (u64 X : {A, B}) {
                    u64 gX = apply2_fast(gi, X);
                    int gloc = 0;
                    for (int i = 0; i < k; ++i) if ((gX >> canon_U_bits[uid][i]) & 1ULL) gloc |= (1 << i);
                    if (gloc < best_loc) best_loc = gloc;
                }
            }
            canon_loc_for[uid][loc] = best_loc;
            if (best_loc == loc) tasks.push_back({uid, loc, A, B});
        }
    }
    std::cout << "Total canonical non-33 (uid, loc) HiGHS MILP tasks: " << tasks.size() << "\n" << std::flush;

    std::atomic<size_t> done{0};
    #pragma omp parallel for schedule(dynamic, 16)
    for (size_t ti = 0; ti < tasks.size(); ++ti) {
        const auto& tk = tasks[ti];
        int k = canon_U_k[tk.uid];
        u64 av2 = ALL49 & ~closed_nbr49(tk.B);
        u64 av6 = ALL49 & ~closed_nbr49(tk.A);
        std::array<u64, 7> sl{};
        int rem_max = t_worker.solve_max_rem(tk.A, tk.B, av2, av6, sl);
        int tot = k + rem_max;
        if (tot > 32) {
            #pragma omp critical
            {
                std::cerr << "UNEXPECTED tot=" << tot << " on non-33 uid=" << tk.uid << " loc=" << tk.loc << "\n";
                std::abort();
            }
        }
        EXACT_MAX[tk.uid][tk.loc] = (uint8_t)tot;
        size_t d = ++done;
        if (d % 2000 == 0 || d == tasks.size()) {
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            #pragma omp critical
            std::cout << "  solved " << d << "/" << tasks.size() << " (" << std::fixed << std::setprecision(1) << dt << "s)\n" << std::flush;
        }
    }

    // Fill orbits
    for (int uid = 0; uid < 364; ++uid) {
        int k = canon_U_k[uid];
        for (int loc = 0; loc < (1 << k); ++loc) {
            if (EXACT_MAX[uid][loc] == 0) {
                int c = canon_loc_for[uid][loc];
                assert(c >= 0 && EXACT_MAX[uid][c] > 0);
                EXACT_MAX[uid][loc] = EXACT_MAX[uid][c];
            }
        }
    }

    auto dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::map<int, int> exact_hist, gap_hist, k_min_hist;
    for (int uid = 0; uid < 364; ++uid) {
        int k = canon_U_k[uid];
        std::array<bool, 1024> is33{};
        for (uint16_t loc : ac49_valid_loc[uid]) is33[loc] = true;
        for (int loc = 0; loc < (1 << k); ++loc) {
            if (is33[loc]) continue;
            int pA = popc((u64)loc), pB = k - pA;
            int naive_ub = std::min({32, 30 + pA, 30 + pB, 30 + k / 2});
            int ex = EXACT_MAX[uid][loc];
            exact_hist[ex]++;
            gap_hist[naive_ub - ex]++;
            if (!k_min_hist.count(k) || ex < k_min_hist[k]) k_min_hist[k] = ex;
        }
    }
    std::cout << "Done in " << std::fixed << std::setprecision(2) << dt << "s!\n";
    std::cout << "Exact max_cube histogram across all non-33 (uid, loc) pairs:\n";
    for (auto& kv : exact_hist) std::cout << "  max_cube=" << kv.first << " (deficit=" << (33 - kv.first) << "): " << kv.second << "\n";
    std::cout << "Improvement (naive_ub - exact_max) histogram:\n";
    for (auto& kv : gap_hist) std::cout << "  sharper_by=" << kv.first << ": " << kv.second << "\n";
    std::cout << "Min exact max_cube per k=|U|:\n";
    for (auto& kv : k_min_hist) std::cout << "  k=" << kv.first << " min_max=" << kv.second << "\n";

    std::ofstream ofs("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/exact_max_cube_2slice.bin", std::ios::binary);
    ofs.write((char*)EXACT_MAX, sizeof(EXACT_MAX));
    // Also save canon_U_list + canon_U_k so downstream tools can verify alignment
    std::ofstream ofs_meta("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/exact_max_cube_meta.bin", std::ios::binary);
    ofs_meta.write((char*)canon_U_list.data(), 364 * sizeof(u64));
    ofs_meta.write((char*)canon_U_k.data(), 364 * sizeof(int));
    return 0;
}
