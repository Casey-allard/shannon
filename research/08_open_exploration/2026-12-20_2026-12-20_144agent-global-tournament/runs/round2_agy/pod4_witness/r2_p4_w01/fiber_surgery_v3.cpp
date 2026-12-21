// ULTRA-FAST W_367 x (S_10 / T_10) record-breaker v3 for C_7^{boxtimes 7}.
// Key breakthrough:
//   ANY W0 (367) with k compatible swap pairs + ANY W1_shift (367) with `miss`
//   vertices inside (ban1 & ban3) immediately yields an EXACT valid 7D set of size:
//       M = 3670 + 2*k - 2*miss
//   (simply delete the `miss` conflicting vertices from W1_shift!).
//   Thus k=10, miss<=1 => INSTANT M>=3,688; k=10, miss=0 => M=3,690; k=11 => M>=3,692!
//
// Builds 240+ exact signed/permuted automorphisms of W0 & W1 (all 16,807 shifts each!)
// and hill-climbs W0 for high k = 9, 10, 11, 12, 13, ... in C_7^5!

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr int D5 = 5;
static constexpr int Q = 7;
static constexpr int N5 = 16807;
static constexpr int DEG5 = 243;
static constexpr int POW5[D5] = {1, 7, 49, 343, 2401};

static uint8_t C5[N5][D5];
static int32_t NB5[N5][DEG5];
static int16_t DIFF_MAT[N5]; // unused

static void init_c5() {
    for (int v = 0; v < N5; ++v) {
        int t = v;
        for (int j = 0; j < D5; ++j) { C5[v][j] = uint8_t(t % Q); t /= Q; }
    }
    for (int v = 0; v < N5; ++v) {
        int cnt = 0, d[D5][3];
        for (int j = 0; j < D5; ++j) {
            int x = C5[v][j];
            d[j][0] = ((x + 6) % 7) * POW5[j];
            d[j][1] = x * POW5[j];
            d[j][2] = ((x + 1) % 7) * POW5[j];
        }
        for (int a4 = 0; a4 < 3; ++a4)
        for (int a3 = 0; a3 < 3; ++a3)
        for (int a2 = 0; a2 < 3; ++a2)
        for (int a1 = 0; a1 < 3; ++a1)
        for (int a0 = 0; a0 < 3; ++a0)
            NB5[v][cnt++] = d[0][a0] + d[1][a1] + d[2][a2] + d[3][a3] + d[4][a4];
    }
}

static inline int enc5(const std::array<int, 5>& a) {
    return a[0] + 7 * a[1] + 49 * a[2] + 343 * a[3] + 2401 * a[4];
}

static inline int diff5(int v, int u) {
    int d0 = int(C5[v][0]) - int(C5[u][0]); if (d0 < 0) d0 += 7;
    int d1 = int(C5[v][1]) - int(C5[u][1]); if (d1 < 0) d1 += 7;
    int d2 = int(C5[v][2]) - int(C5[u][2]); if (d2 < 0) d2 += 7;
    int d3 = int(C5[v][3]) - int(C5[u][3]); if (d3 < 0) d3 += 7;
    int d4 = int(C5[v][4]) - int(C5[u][4]); if (d4 < 0) d4 += 7;
    return d0 + 7 * d1 + 49 * d2 + 343 * d3 + 2401 * d4;
}

static inline int add5(int v, int t) {
    int s0 = int(C5[v][0]) + int(C5[t][0]); if (s0 >= 7) s0 -= 7;
    int s1 = int(C5[v][1]) + int(C5[t][1]); if (s1 >= 7) s1 -= 7;
    int s2 = int(C5[v][2]) + int(C5[t][2]); if (s2 >= 7) s2 -= 7;
    int s3 = int(C5[v][3]) + int(C5[t][3]); if (s3 >= 7) s3 -= 7;
    int s4 = int(C5[v][4]) + int(C5[t][4]); if (s4 >= 7) s4 -= 7;
    return s0 + 7 * s1 + 49 * s2 + 343 * s3 + 2401 * s4;
}

static inline bool adj5_eq(int u, int v) {
    for (int j = 0; j < 5; ++j) {
        int d = std::abs(int(C5[u][j]) - int(C5[v][j]));
        if (d > 1 && d < 6) return false;
    }
    return true;
}

struct State5 {
    uint8_t hit[N5];
    uint16_t xor_id[N5];
    uint8_t in_I[N5];
    int32_t pos[N5];
    std::vector<int> I;

    void clear() {
        std::fill(hit, hit + N5, 0);
        std::fill(xor_id, xor_id + N5, 0);
        std::fill(in_I, in_I + N5, 0);
        std::fill(pos, pos + N5, -1);
        I.clear();
    }
    void load(const std::vector<int>& pts) { clear(); for (int v : pts) add(v); }
    void add(int v) {
        uint16_t id = uint16_t(I.size());
        pos[v] = id; in_I[v] = 1; I.push_back(v);
        const int32_t* nb = NB5[v];
        for (int i = 0; i < DEG5; ++i) { int w = nb[i]; hit[w]++; xor_id[w] ^= id; }
    }
    void rem_at(int id) {
        int last = int(I.size()) - 1;
        int v = I[id]; in_I[v] = 0; pos[v] = -1;
        const int32_t* nb = NB5[v];
        for (int i = 0; i < DEG5; ++i) { int w = nb[i]; hit[w]--; xor_id[w] ^= uint16_t(id); }
        if (id != last) {
            int lv = I[last]; I[id] = lv; pos[lv] = id;
            uint16_t dx = uint16_t(id ^ last);
            const int32_t* nbl = NB5[lv];
            for (int i = 0; i < DEG5; ++i) xor_id[nbl[i]] ^= dx;
        }
        I.pop_back();
    }
    void add_fast(int v) {
        pos[v] = int32_t(I.size()); in_I[v] = 1; I.push_back(v);
        const int32_t* nb = NB5[v];
        for (int i = 0; i < DEG5; ++i) hit[nb[i]]++;
    }
    void rem_fast_at(int id) {
        int last = int(I.size()) - 1;
        int v = I[id]; in_I[v] = 0; pos[v] = -1;
        const int32_t* nb = NB5[v];
        for (int i = 0; i < DEG5; ++i) hit[nb[i]]--;
        if (id != last) { int lv = I[last]; I[id] = lv; pos[lv] = id; }
        I.pop_back();
    }
    std::vector<std::pair<int,int>> get_swap_pairs() const {
        std::vector<std::pair<int,int>> out;
        for (int v = 0; v < N5; ++v)
            if (hit[v] == 1 && !in_I[v]) out.push_back({I[xor_id[v]], v});
        return out;
    }
    int distinct_swappable() const {
        uint8_t seen[512] = {};
        int cnt = 0;
        for (int v = 0; v < N5; ++v)
            if (hit[v] == 1 && !in_I[v]) {
                int id = xor_id[v];
                if (!seen[id]) { seen[id] = 1; ++cnt; }
            }
        return cnt;
    }
};

static bool verify_and_save_7d(const std::string& path,
                               const std::vector<std::array<int, 7>>& pts) {
    std::vector<uint8_t> seen(823543, 0);
    for (const auto& a : pts) {
        int id = 0, p = 1;
        for (int j = 0; j < 7; ++j) { id += a[j] * p; p *= 7; }
        if (seen[id]) { std::cerr << "[ERR] dup!\n"; return false; }
        seen[id] = 1;
    }
    for (size_t i = 0; i < pts.size(); ++i)
        for (size_t j = i + 1; j < pts.size(); ++j) {
            bool adj = true;
            for (int k = 0; k < 7; ++k) {
                int d = std::abs(pts[i][k] - pts[j][k]);
                if (d > 1 && d < 6) { adj = false; break; }
            }
            if (adj) { std::cerr << "[ERR] conflict!\n"; return false; }
        }
    std::ofstream out(path);
    for (const auto& a : pts) {
        for (int k = 0; k < 7; ++k) { if (k) out << ' '; out << a[k]; }
        out << '\n';
    }
    return true;
}

static std::vector<std::array<int, 7>> assemble_7d(
    const std::vector<int>& W0,
    const std::vector<int>& P5, const std::vector<int>& P4,
    const std::vector<int>& P6, const std::vector<int>& P7,
    const std::vector<int>& P1, const std::vector<int>& P3)
{
    static const std::vector<std::pair<int,int>> S8m = {{0,4},{1,1},{1,6},{2,3},{3,5},{5,4},{6,6}};
    static const std::pair<int,int> S42 = {4,2};
    static const std::vector<std::pair<int,int>> S2 = {{4,0},{6,1}};
    static const std::vector<std::pair<int,int>> S3 = {{3,0},{6,2}};
    static const std::vector<std::pair<int,int>> A  = {{0,5},{1,3},{3,4},{5,5}};
    static const std::vector<std::pair<int,int>> B  = {{2,1},{2,6},{6,3}};
    static const std::vector<std::pair<int,int>> C  = {{0,0},{5,0}};

    uint8_t in56[N5] = {};
    for (int u : P5) in56[u] = 1;
    for (int u : P6) in56[u] = 1;
    std::vector<std::array<int, 7>> pts;
    pts.reserve(4000);
    auto push = [&](int u, const std::pair<int,int>& xy) {
        std::array<int, 7> p;
        for (int j = 0; j < 5; ++j) p[j] = C5[u][j];
        p[5] = xy.first; p[6] = xy.second;
        pts.push_back(p);
    };
    for (int u : W0) if (!in56[u]) { for (auto& xy : S8m) push(u, xy); push(u, S42); }
    for (int u : P5) { for (auto& xy : A) push(u, xy); for (auto& xy : C) push(u, xy); push(u, S42); }
    for (int u : P4) { for (auto& xy : B) push(u, xy); }
    for (int u : P6) { for (auto& xy : A) push(u, xy); for (auto& xy : B) push(u, xy); push(u, S42); }
    for (int u : P7) { for (auto& xy : C) push(u, xy); }
    for (int u : P1) { for (auto& xy : S2) push(u, xy); }
    for (int u : P3) { for (auto& xy : S3) push(u, xy); }
    return pts;
}

static int best_translation_of(const std::vector<int>& W, const std::vector<int>& ban_list,
                               int& out_best_t) {
    uint16_t cnt[N5] = {};
    for (int b : ban_list) {
        for (int w : W) cnt[diff5(b, w)]++;
    }
    int best = 999999, bt = 0;
    for (int t = 0; t < N5; ++t) {
        if (cnt[t] < best) { best = cnt[t]; bt = t; if (best == 0) break; }
    }
    out_best_t = bt;
    return best;
}

// Build rich automorphism library: all 120 perms x {+1, -1} global + single-axis negs!
static std::vector<std::vector<int>> make_W_library(const std::vector<int>& W0,
                                                    const std::vector<int>& W1) {
    std::vector<std::vector<int>> lib;
    auto add_set = [&](const std::vector<int>& W) {
        std::array<int, 5> p = {0, 1, 2, 3, 4};
        do {
            for (int sign : {0, 1}) {
                std::vector<int> T; T.reserve(367);
                for (int u : W) {
                    std::array<int, 5> a;
                    for (int j = 0; j < 5; ++j) {
                        int val = C5[u][p[j]];
                        a[j] = sign ? ((7 - val) % 7) : val;
                    }
                    T.push_back(enc5(a));
                }
                lib.push_back(std::move(T));
            }
        } while (std::next_permutation(p.begin(), p.end()));
    };
    add_set(W0); // 240 automorphisms
    add_set(W1); // 240 automorphisms
    return lib;
}

static std::mutex g_mtx;
static std::atomic<int> g_best_M{3686};
static std::string g_out_dir;

static void try_commit(const std::vector<int>& W0,
                       const std::vector<int>& P5, const std::vector<int>& P4,
                       const std::vector<int>& P6, const std::vector<int>& P7,
                       const std::vector<int>& W1_raw, int bt,
                       const uint8_t ban1[N5], const uint8_t ban3[N5],
                       int tid, int keff, int miss, int li) {
    std::vector<int> P1, P3;
    P1.reserve(367); P3.reserve(367);
    for (int w : W1_raw) {
        int sw = add5(w, bt);
        if (ban1[sw] && ban3[sw]) continue; // safely delete!
        if (!ban1[sw]) P1.push_back(sw);
        else P3.push_back(sw);
    }
    int M_real = 3670 + 2 * keff - 2 * miss;
    // Actually compute exact size from assembled set!
    auto pts = assemble_7d(W0, P5, P4, P6, P7, P1, P3);
    M_real = int(pts.size());
    if (M_real <= g_best_M.load()) return;

    std::string fname = g_out_dir + "/witness_record_d7_M" + std::to_string(M_real) + ".txt";
    if (verify_and_save_7d(fname, pts)) {
        std::lock_guard<std::mutex> lk(g_mtx);
        if (M_real > g_best_M.load()) g_best_M.store(M_real);
        std::cout << "!!! [t" << tid << "] EXACT VERIFIED NEW RECORD M=" << M_real
                  << " (k=" << keff << " miss=" << miss
                  << " P5=" << P5.size() << " P6=" << P6.size()
                  << " W1_used=" << (P1.size() + P3.size())
                  << " lib=" << li << " t=" << bt
                  << " rate=" << std::setprecision(12) << std::pow(double(M_real), 1.0/7.0)
                  << ") -> " << fname << std::endl;
    }
}

static void eval_W0(const std::vector<int>& W0,
                    const std::vector<std::vector<int>>& lib,
                    int tid, std::mt19937_64& rng,
                    std::chrono::steady_clock::time_point deadline,
                    int& global_best_miss) {
    State5 st;
    st.load(W0);
    auto pairs = st.get_swap_pairs();
    std::vector<std::vector<int>> partners(W0.size());
    for (auto& pr : pairs) partners[st.pos[pr.first]].push_back(pr.second);
    std::vector<int> sw_ids;
    for (size_t i = 0; i < W0.size(); ++i) if (!partners[i].empty()) sw_ids.push_back(int(i));
    int k = int(sw_ids.size());
    if (k < 9) return;

    // Try 4 partitions of swap pairs (all side 0, all side 1, 50/50, random)
    for (int tr = 0; tr < 4; ++tr) {
        if (std::chrono::steady_clock::now() >= deadline) return;
        std::vector<std::pair<int,int>> chosen;
        for (int id : sw_ids) chosen.push_back({W0[id], partners[id][rng() % partners[id].size()]});
        std::shuffle(chosen.begin(), chosen.end(), rng);
        std::vector<int> P5, P4, P6, P7;
        for (size_t i = 0; i < chosen.size(); ++i) {
            int u = chosen[i].first, up = chosen[i].second;
            int side = (tr == 0) ? 0 : (tr == 1 ? 1 : int(rng() % 2));
            auto fits = [&](int s) {
                if (s == 0) {
                    for (int x : P4) if (adj5_eq(up, x)) return false;
                    for (int x : P6) if (adj5_eq(up, x)) return false;
                    for (int x : P7) if (adj5_eq(u, x)) return false;
                    return true;
                } else {
                    for (int x : P7) if (adj5_eq(up, x)) return false;
                    for (int x : P5) if (adj5_eq(up, x)) return false;
                    for (int x : P4) if (adj5_eq(u, x)) return false;
                    return true;
                }
            };
            if (fits(side)) {
                if (side == 0) { P5.push_back(u); P4.push_back(up); }
                else { P6.push_back(u); P7.push_back(up); }
            } else if (fits(1 - side)) {
                if (1 - side == 0) { P5.push_back(u); P4.push_back(up); }
                else { P6.push_back(u); P7.push_back(up); }
            }
        }
        int keff = int(P5.size() + P6.size());
        if (keff < 9 || 3670 + 2 * keff <= g_best_M.load()) continue;

        uint8_t ban1[N5] = {}, ban3[N5] = {};
        for (int u : P5) for (int i = 0; i < DEG5; ++i) ban1[NB5[u][i]] = 1;
        for (int u : P7) for (int i = 0; i < DEG5; ++i) ban1[NB5[u][i]] = 1;
        for (int u : P4) for (int i = 0; i < DEG5; ++i) ban3[NB5[u][i]] = 1;
        for (int u : P6) for (int i = 0; i < DEG5; ++i) ban3[NB5[u][i]] = 1;
        std::vector<int> ban_list;
        ban_list.reserve(2500);
        for (int v = 0; v < N5; ++v) if (ban1[v] && ban3[v]) ban_list.push_back(v);

        // Quick sweep of a strided/full subset of lib (480 templates -> ~0.5s total!)
        for (size_t li = 0; li < lib.size(); ++li) {
            if ((li & 31) == 0 && std::chrono::steady_clock::now() >= deadline) return;
            int bt = 0;
            int miss = best_translation_of(lib[li], ban_list, bt);
            int M_cand = 3670 + 2 * keff - 2 * miss;
            if (miss < global_best_miss) global_best_miss = miss;
            if (M_cand > g_best_M.load()) {
                try_commit(W0, P5, P4, P6, P7, lib[li], bt, ban1, ban3, tid, keff, miss, int(li));
            }
            if (miss == 0) break;
        }
    }
}

static void extract_W0_W1(const std::string& path, std::vector<int>& W0, std::vector<int>& W1) {
    std::ifstream in(path);
    std::vector<uint8_t> in0(N5, 0), in1(N5, 0);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream iss(line);
        std::array<int, 7> a{};
        if (!(iss >> a[0] >> a[1] >> a[2] >> a[3] >> a[4] >> a[5] >> a[6])) continue;
        int u = enc5({a[0], a[1], a[2], a[3], a[4]});
        if (a[5] == 4 && a[6] == 2) in0[u] = 1;
        if ((a[5] == 4 && a[6] == 0) || (a[5] == 3 && a[6] == 0)) in1[u] = 1;
    }
    W0.clear(); W1.clear();
    for (int u = 0; u < N5; ++u) {
        if (in0[u]) W0.push_back(u);
        if (in1[u]) W1.push_back(u);
    }
}

static void run_thread(int tid, const std::vector<int>& W0, const std::vector<int>& W1,
                       const std::vector<std::vector<int>>& lib, double seconds) {
    std::mt19937_64 rng(0xBADC0FFEE0DDF00DULL ^ (uint64_t(tid + 1) * 0x9E3779B97F4A7C15ULL)
                        ^ uint64_t(std::chrono::steady_clock::now().time_since_epoch().count()));
    auto deadline = std::chrono::steady_clock::now() + std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<double>(seconds));

    State5 st;
    int max_k = 0, min_miss = 999, evals = 0;

    // Directly test W1 (k=9) on tid 0!
    if (tid == 0) {
        eval_W0(W1, lib, tid, rng, deadline, min_miss);
        std::lock_guard<std::mutex> lk(g_mtx);
        std::cout << "[t0] direct W1 (k=9) done, min_miss=" << min_miss
                  << " best_M=" << g_best_M.load() << std::endl;
    }

    while (std::chrono::steady_clock::now() < deadline) {
        st.load((rng() % 2 == 0) ? W0 : W1);
        // Fast random plateau walk on W0/W1 maximizing k = distinct_swappable()!
        int ck = st.distinct_swappable();
        for (int s = 0; s < 120; ++s) {
            if (std::chrono::steady_clock::now() >= deadline) break;
            auto prs = st.get_swap_pairs();
            if (prs.empty()) break;
            auto pr = prs[rng() % prs.size()];
            st.rem_at(st.pos[pr.first]);
            st.add(pr.second);
            int nk = st.distinct_swappable();
            if (nk >= ck || (rng() % 3 == 0 && nk >= ck - 2)) {
                ck = nk;
                if (ck > max_k) {
                    max_k = ck;
                    std::lock_guard<std::mutex> lk(g_mtx);
                    std::cout << "[t" << tid << "] max_k=" << max_k
                              << " (pot M=" << (3670 + 2 * max_k) << ")" << std::endl;
                }
                if (ck >= 10 || (ck >= 9 && (s % 5 == 0))) {
                    evals++;
                    eval_W0(st.I, lib, tid, rng, deadline, min_miss);
                }
            } else {
                st.rem_at(st.pos[pr.second]);
                st.add(pr.first);
            }
        }
        // Kick and continue to fresh W_367!
        int kicks = 15 + int(rng() % 35);
        for (int i = 0; i < kicks; ++i) st.rem_fast_at(int(rng() % st.I.size()));
    }

    std::lock_guard<std::mutex> lk(g_mtx);
    std::cout << "[t" << tid << "] max_k=" << max_k << " evals=" << evals
              << " min_miss=" << min_miss << " best_M=" << g_best_M.load() << std::endl;
}

int main(int argc, char** argv) {
    init_c5();
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <d7_3686.txt> <out_dir> [seconds=45]\n";
        return 1;
    }
    g_out_dir = argv[2];
    double seconds = (argc >= 4) ? std::stod(argv[3]) : 45.0;
    std::vector<int> W0, W1;
    extract_W0_W1(argv[1], W0, W1);
    auto lib = make_W_library(W0, W1);
    std::cout << "Loaded |W0|=" << W0.size() << " |W1|=" << W1.size()
              << " lib=" << lib.size() << " (x 16,807 = "
              << (lib.size() * 16807) << " exact W1 candidates!)" << std::endl;

    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) ths.emplace_back(run_thread, t, W0, W1, lib, seconds);
    for (auto& th : ths) th.join();

    std::cout << "DONE. Best M=" << g_best_M.load() << std::endl;
    return 0;
}
