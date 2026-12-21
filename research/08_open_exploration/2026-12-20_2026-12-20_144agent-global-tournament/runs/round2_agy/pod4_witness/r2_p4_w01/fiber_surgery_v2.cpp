// ULTRA-FAST W_367 x (S_10 / T_10) fiber-surgery solver v2 for C_7^{boxtimes 7}.
// Upgrade over v1:
//   - Generates a library of diverse W_367 sets (seeds W0, W1, Wref + SA-generated)
//     and tests ALL 16,807 translations (W + t mod 7) against ban = ban1 & ban3!
//   - Also checks signed/reversed symmetries of W0/W1/Wref (even wider coverage!).
//   - If ANY W_cand has 0 vertices in (ban1 & ban3) -> INSTANT M = 3670 + 2k WITNESS!
//   - If a W_cand has 1..8 vertices in (ban1 & ban3) -> fast targeted repair SA from W_cand!
//   - Prints exact best k and min |(W + t) ∩ (ban1 & ban3)| so we see exact headroom!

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
static int32_t SUB5[N5]; // wait: pairwise difference (v - u) mod 7 encoded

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
    int v = 0;
    for (int j = 0; j < 5; ++j) v += a[j] * POW5[j];
    return v;
}

static inline int diff5(int v, int u) {
    int r = 0;
    for (int j = 0; j < 5; ++j) {
        int d = int(C5[v][j]) - int(C5[u][j]);
        if (d < 0) d += 7;
        r += d * POW5[j];
    }
    return r;
}

static inline int add5(int v, int t) {
    int r = 0;
    for (int j = 0; j < 5; ++j) {
        int s = int(C5[v][j]) + int(C5[t][j]);
        if (s >= 7) s -= 7;
        r += s * POW5[j];
    }
    return r;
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
        int v = I[id];
        in_I[v] = 0; pos[v] = -1;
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
        std::vector<uint8_t> seen(I.size(), 0);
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

    std::vector<uint8_t> in56(N5, 0);
    for (int u : P5) in56[u] = 1;
    for (int u : P6) in56[u] = 1;
    std::vector<std::array<int, 7>> pts;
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

// Fast exact check: for a template W (367 vertices), count |((W + t) ∩ ban_both)|
// for ALL 16,807 translations t in Z_7^5 using sparse convolution over ban_both!
// Wait: |ban_both| <= ~1,200, |W| = 367 => ~440k integer adds (~0.5 milliseconds!!).
static int best_translation_of(const std::vector<int>& W, const std::vector<int>& ban_list,
                               int& out_best_t) {
    uint16_t cnt[N5] = {};
    for (int b : ban_list) {
        for (int w : W) {
            cnt[diff5(b, w)]++;
        }
    }
    int best = 999999, bt = 0;
    for (int t = 0; t < N5; ++t) {
        if (cnt[t] < best) { best = cnt[t]; bt = t; if (best == 0) break; }
    }
    out_best_t = bt;
    return best;
}

// Given a starting W1_init (size 367) with ONLY 1..8 vertices in ban_both, try to repair it
// to 0 vertices in ban_both (still independent of size 367)!
static bool repair_W1_from_shift(const std::vector<int>& W1_shift,
                                 const uint8_t ban1[N5], const uint8_t ban3[N5],
                                 int steps, std::mt19937_64& rng,
                                 std::vector<int>& out_P1, std::vector<int>& out_P3) {
    uint8_t ban_both[N5];
    for (int v = 0; v < N5; ++v) ban_both[v] = (ban1[v] && ban3[v]) ? 1 : 0;

    State5 st;
    st.clear();
    // Load all valid vertices of W1_shift, mark bad ones for replacement!
    std::vector<int> bad;
    for (int u : W1_shift) {
        if (!ban_both[u]) st.add_fast(u);
        else bad.push_back(u);
    }
    // Wait: try greedy fill first!
    for (int v = 0; v < N5; ++v) {
        if (!ban_both[v] && !st.in_I[v] && st.hit[v] == 0) st.add_fast(v);
    }
    if (st.I.size() >= 367) {
        out_P1.clear(); out_P3.clear();
        for (int u : st.I) { if (!ban1[u]) out_P1.push_back(u); else out_P3.push_back(u); }
        return true;
    }
    // Top up to 367 using min-hit ALLOWED vertices!
    std::vector<int> allowed;
    allowed.reserve(N5);
    for (int v = 0; v < N5; ++v) if (!ban_both[v]) allowed.push_back(v);

    while (int(st.I.size()) < 367) {
        int bh = 999;
        std::vector<int> cs;
        for (int v : allowed) {
            if (!st.in_I[v]) {
                int h = st.hit[v];
                if (h < bh) { bh = h; cs.clear(); cs.push_back(v); }
                else if (h == bh && cs.size() < 64) cs.push_back(v);
            }
        }
        if (cs.empty()) return false;
        st.add_fast(cs[rng() % cs.size()]);
    }

    // Fast conflict SA ONLY inside allowed!
    int C = 0;
    std::vector<int> conf, pool;
    auto rebuild = [&]() {
        C = 0; conf.clear(); pool.clear();
        for (int u : st.I) if (st.hit[u] > 1) { C += st.hit[u] - 1; conf.push_back(u); }
        C /= 2;
        for (int v : allowed) if (!st.in_I[v] && st.hit[v] <= 1) pool.push_back(v);
        if (pool.size() < 200) {
            for (int v : allowed) if (!st.in_I[v] && st.hit[v] == 2) pool.push_back(v);
        }
    };
    rebuild();
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    for (int s = 0; s < steps; ++s) {
        if (C == 0) {
            out_P1.clear(); out_P3.clear();
            for (int u : st.I) { if (!ban1[u]) out_P1.push_back(u); else out_P3.push_back(u); }
            return true;
        }
        if (conf.empty() || pool.size() < 40) rebuild();
        if (C == 0) {
            out_P1.clear(); out_P3.clear();
            for (int u : st.I) { if (!ban1[u]) out_P1.push_back(u); else out_P3.push_back(u); }
            return true;
        }
        int u = conf[rng() % conf.size()];
        if (st.pos[u] < 0 || st.hit[u] <= 1) { rebuild(); continue; }
        int gain = st.hit[u] - 1;
        st.rem_fast_at(st.pos[u]);

        int bv = -1, bh = 999;
        int psz = int(pool.size());
        int ns = std::min(psz, 40);
        for (int k = 0; k < ns; ++k) {
            int idx = int(rng() % psz);
            int v = pool[idx];
            if (st.in_I[v] || st.hit[v] > 2) {
                pool[idx] = pool.back(); pool.pop_back(); --psz;
                if (psz == 0) break;
                continue;
            }
            if (st.hit[v] < bh) { bh = st.hit[v]; bv = v; if (bh == 0) break; }
        }
        double T = 0.8 * std::pow(0.06, double(s) / double(steps));
        int dC = bh - gain;
        if (bv >= 0 && (dC <= 0 || u01(rng) < std::exp(-double(dC) / T))) {
            st.add_fast(bv);
            C += dC;
            if (st.hit[bv] > 1) conf.push_back(bv);
            if (!st.in_I[u] && st.hit[u] <= 2) pool.push_back(u);
        } else {
            st.add_fast(u);
        }
        if ((s & 511) == 0) rebuild();
    }
    return false;
}

static std::vector<std::vector<int>> make_W_library(const std::vector<int>& W0,
                                                    const std::vector<int>& W1,
                                                    const std::vector<int>& Wref) {
    std::vector<std::vector<int>> lib;
    // Include seeds + all 2^5 sign flips? Just 4 reversals + cyclic shifts + seeds!
    auto add_sym = [&](const std::vector<int>& W) {
        lib.push_back(W);
        // Global negation x -> -x
        std::vector<int> neg; neg.reserve(W.size());
        for (int u : W) {
            std::array<int, 5> a;
            for (int j = 0; j < 5; ++j) a[j] = (7 - C5[u][j]) % 7;
            neg.push_back(enc5(a));
        }
        lib.push_back(neg);
        // Also cyclic shifts of axes!
        for (int sh = 1; sh < 5; ++sh) {
            std::vector<int> cs; cs.reserve(W.size());
            for (int u : W) {
                std::array<int, 5> a;
                for (int j = 0; j < 5; ++j) a[j] = C5[u][(j + sh) % 5];
                cs.push_back(enc5(a));
            }
            lib.push_back(cs);
        }
        // Single-axis negations
        for (int ax = 0; ax < 5; ++ax) {
            std::vector<int> sn; sn.reserve(W.size());
            for (int u : W) {
                std::array<int, 5> a;
                for (int j = 0; j < 5; ++j) a[j] = (j == ax) ? (7 - C5[u][j]) % 7 : C5[u][j];
                sn.push_back(enc5(a));
            }
            lib.push_back(sn);
        }
    };
    add_sym(W0);
    add_sym(W1);
    if (Wref.size() == 367) add_sym(Wref);
    return lib;
}

static std::mutex g_mtx;
static std::atomic<int> g_best_M{3686};
static std::string g_out_dir;

static int test_W0_fast(const std::vector<int>& W0,
                        const std::vector<std::vector<int>>& lib,
                        int tid, std::mt19937_64& rng,
                        int min_k, int& out_best_miss) {
    State5 st;
    st.load(W0);
    auto pairs = st.get_swap_pairs();
    std::vector<std::vector<int>> partners(W0.size());
    for (auto& pr : pairs) partners[st.pos[pr.first]].push_back(pr.second);
    std::vector<int> sw_ids;
    for (size_t i = 0; i < W0.size(); ++i) if (!partners[i].empty()) sw_ids.push_back(int(i));
    int k = int(sw_ids.size());
    if (k < min_k) return 0;

    int best_miss = 999999;
    int ntries = (k >= 10) ? 12 : 6;
    for (int tr = 0; tr < ntries; ++tr) {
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
        if (keff < min_k || 3670 + 2 * keff <= g_best_M.load()) continue;

        uint8_t ban1[N5] = {}, ban3[N5] = {};
        for (int u : P5) for (int i = 0; i < DEG5; ++i) ban1[NB5[u][i]] = 1;
        for (int u : P7) for (int i = 0; i < DEG5; ++i) ban1[NB5[u][i]] = 1;
        for (int u : P4) for (int i = 0; i < DEG5; ++i) ban3[NB5[u][i]] = 1;
        for (int u : P6) for (int i = 0; i < DEG5; ++i) ban3[NB5[u][i]] = 1;
        std::vector<int> ban_list;
        ban_list.reserve(2500);
        for (int v = 0; v < N5; ++v) if (ban1[v] && ban3[v]) ban_list.push_back(v);

        // Sweep EVERY template W in lib over ALL 16,807 translations!
        int cur_best_miss = 999999, cur_best_lib = 0, cur_best_t = 0;
        for (size_t li = 0; li < lib.size(); ++li) {
            int bt = 0;
            int miss = best_translation_of(lib[li], ban_list, bt);
            if (miss < cur_best_miss) {
                cur_best_miss = miss; cur_best_lib = int(li); cur_best_t = bt;
            }
            if (miss == 0) {
                // INSTANT ZERO-SA RECORD!!
                std::vector<int> P1, P3;
                for (int w : lib[li]) {
                    int sw = add5(w, bt);
                    if (!ban1[sw]) P1.push_back(sw);
                    else P3.push_back(sw);
                }
                auto pts = assemble_7d(W0, P5, P4, P6, P7, P1, P3);
                int M_real = int(pts.size());
                std::string fname = g_out_dir + "/witness_fiber_d7_M" + std::to_string(M_real) + ".txt";
                if (verify_and_save_7d(fname, pts)) {
                    std::lock_guard<std::mutex> lk(g_mtx);
                    if (M_real > g_best_M.load()) g_best_M.store(M_real);
                    std::cout << "!!! [t" << tid << "] INSTANT EXACT RECORD M=" << M_real
                              << " (k=" << keff << " miss=0 lib=" << li << " t=" << bt
                              << " rate=" << std::setprecision(12) << std::pow(double(M_real), 1.0/7.0)
                              << ") -> " << fname << std::endl;
                }
                out_best_miss = 0;
                return M_real;
            }
        }
        if (cur_best_miss < best_miss) best_miss = cur_best_miss;

        // If miss is small (<= 10), run fast targeted repair from that shifted W_367!
        if (cur_best_miss <= 10) {
            std::vector<int> W1_sh;
            W1_sh.reserve(367);
            for (int w : lib[cur_best_lib]) W1_sh.push_back(add5(w, cur_best_t));
            std::vector<int> P1, P3;
            if (repair_W1_from_shift(W1_sh, ban1, ban3, 25000, rng, P1, P3)) {
                auto pts = assemble_7d(W0, P5, P4, P6, P7, P1, P3);
                int M_real = int(pts.size());
                std::string fname = g_out_dir + "/witness_fiber_d7_M" + std::to_string(M_real) + ".txt";
                if (verify_and_save_7d(fname, pts)) {
                    std::lock_guard<std::mutex> lk(g_mtx);
                    if (M_real > g_best_M.load()) g_best_M.store(M_real);
                    std::cout << "!!! [t" << tid << "] REPAIRED EXACT RECORD M=" << M_real
                              << " (k=" << keff << " init_miss=" << cur_best_miss
                              << " rate=" << std::setprecision(12) << std::pow(double(M_real), 1.0/7.0)
                              << ") -> " << fname << std::endl;
                }
                out_best_miss = 0;
                return M_real;
            }
        }
    }
    out_best_miss = best_miss;
    return 0;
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
    std::mt19937_64 rng(0xFEEDFACECAFEBEEFULL ^ (uint64_t(tid + 1) * 0x9E3779B97F4A7C15ULL)
                        ^ uint64_t(std::chrono::steady_clock::now().time_since_epoch().count()));
    auto deadline = std::chrono::steady_clock::now() + std::chrono::duration<double>(seconds);

    if (tid == 0) {
        int miss = 999;
        int r = test_W0_fast(W1, lib, tid, rng, 9, miss);
        std::lock_guard<std::mutex> lk(g_mtx);
        std::cout << "[t0] Direct seed_W1 (k=9): M_new=" << r << " best_miss=" << miss << std::endl;
    }

    State5 st;
    int max_k = 0, min_miss_global = 999;
    uint64_t w_cnt = 0, ge9 = 0;

    while (std::chrono::steady_clock::now() < deadline) {
        int pick = int(rng() % 2);
        st.load(pick == 0 ? W0 : W1);
        int kicks = 8 + int(rng() % 45);
        for (int i = 0; i < kicks; ++i) st.rem_fast_at(int(rng() % st.I.size()));
        std::vector<int> frees;
        for (int v = 0; v < N5; ++v) if (st.hit[v] == 0) frees.push_back(v);
        std::shuffle(frees.begin(), frees.end(), rng);
        for (int v : frees) if (st.hit[v] == 0) st.add_fast(v);
        if (st.I.size() < 367) {
            while (st.I.size() < 367) {
                int bh = 999, bv = -1;
                for (int s = 0; s < 300; ++s) {
                    int v = int(rng() % N5);
                    if (!st.in_I[v] && st.hit[v] < bh) { bh = st.hit[v]; bv = v; if (bh == 0) break; }
                }
                if (bv < 0) break;
                st.add_fast(bv);
            }
            int C = 0;
            for (int u : st.I) if (st.hit[u] > 1) C += st.hit[u] - 1;
            C /= 2;
            std::vector<int> conf;
            for (int s = 0; s < 12000 && C > 0; ++s) {
                if (conf.empty()) {
                    C = 0;
                    for (int u : st.I) if (st.hit[u] > 1) { C += st.hit[u] - 1; conf.push_back(u); }
                    C /= 2;
                    if (C == 0) break;
                }
                int u = conf[rng() % conf.size()];
                if (st.pos[u] < 0 || st.hit[u] <= 1) { conf.clear(); continue; }
                int g = st.hit[u] - 1;
                st.rem_fast_at(st.pos[u]);
                int bh = 999, bv = -1;
                for (int k = 0; k < 100; ++k) {
                    int v = int(rng() % N5);
                    if (!st.in_I[v] && st.hit[v] < bh) { bh = st.hit[v]; bv = v; if (bh == 0) break; }
                }
                if (bv >= 0 && bh <= g + ((rng() % 10 == 0) ? 1 : 0)) {
                    st.add_fast(bv);
                    C += bh - g;
                    if (st.hit[bv] > 1) conf.push_back(bv);
                } else st.add_fast(u);
            }
            if (C != 0) continue;
        }
        auto tmp = st.I;
        st.load(tmp);
        if (st.I.size() != 367) continue;
        w_cnt++;

        // Hill-climb swappable count k!
        int ck = st.distinct_swappable();
        for (int s = 0; s < 40; ++s) {
            auto prs = st.get_swap_pairs();
            if (prs.empty()) break;
            auto pr = prs[rng() % prs.size()];
            st.rem_at(st.pos[pr.first]);
            st.add(pr.second);
            int nk = st.distinct_swappable();
            if (nk >= ck || (rng() % 4 == 0 && nk >= ck - 1)) {
                ck = nk;
                if (ck > max_k) {
                    max_k = ck;
                    std::lock_guard<std::mutex> lk(g_mtx);
                    std::cout << "[t" << tid << "] max_k=" << max_k
                              << " (potential M=" << (3670 + 2 * max_k) << ")" << std::endl;
                }
                if (ck >= 9) {
                    ge9++;
                    int miss = 999;
                    test_W0_fast(st.I, lib, tid, rng, 9, miss);
                    if (miss < min_miss_global) {
                        min_miss_global = miss;
                        std::lock_guard<std::mutex> lk(g_mtx);
                        std::cout << "[t" << tid << "] new min_miss=" << min_miss_global
                                  << " (at k=" << ck << ")" << std::endl;
                    }
                }
            } else {
                st.rem_at(st.pos[pr.second]);
                st.add(pr.first);
            }
            if (std::chrono::steady_clock::now() >= deadline) break;
        }
    }
    std::lock_guard<std::mutex> lk(g_mtx);
    std::cout << "[t" << tid << "] w367=" << w_cnt << " max_k=" << max_k
              << " ge9=" << ge9 << " min_miss=" << min_miss_global << std::endl;
}

int main(int argc, char** argv) {
    init_c5();
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <d7_3686.txt> <out_dir> [seconds=45]\n";
        return 1;
    }
    g_out_dir = argv[2];
    double seconds = (argc >= 4) ? std::stod(argv[3]) : 45.0;
    std::vector<int> W0, W1, Wref;
    extract_W0_W1(argv[1], W0, W1);
    auto lib = make_W_library(W0, W1, Wref);
    std::cout << "Loaded |W0|=" << W0.size() << " |W1|=" << W1.size()
              << " lib_size=" << lib.size() << " templates (x 16,807 shifts each = "
              << (lib.size() * 16807) << " exact W_1 candidates!)" << std::endl;

    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) ths.emplace_back(run_thread, t, W0, W1, lib, seconds);
    for (auto& th : ths) th.join();

    std::cout << "DONE. Best M=" << g_best_M.load() << std::endl;
    return 0;
}
