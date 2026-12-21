// W_367 x (S_10 / T_10) record-breaker v4 for C_7^{boxtimes 7}.
// Minimizes |ban1 & ban3| while maximizing k (number of compatible 1-hit swap pairs)!
// Exact overlap formula:
//   |N[u] cap N[u']| = 3^{5 - diff_l1(u, u')} * 2^{diff_l1(u, u')}
// So diff_l1=2 -> 108, diff_l1=3 -> 72, diff_l1=4 -> 48, diff_l1=5 -> 32!
// Any (k, miss) with k - miss >= 9 IMMEDIATELY yields exact M = 3670 + 2*(k - miss) >= 3688!
// And when k - miss == 8 (e.g. k=9 miss=1, or k=10 miss=2), a fast repair fixes 1 vertex -> M>=3688!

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
    // Count distinct swappable vertices AND sum of 3^{5-d}*2^d overlaps!
    std::pair<int,int> score_swappable() const {
        int16_t best_ov[512];
        for (int i = 0; i < 512; ++i) best_ov[i] = -1;
        static const int OV[6] = {243, 162, 108, 72, 48, 32};
        for (int v = 0; v < N5; ++v) {
            if (hit[v] == 1 && !in_I[v]) {
                int id = xor_id[v];
                int u = I[id];
                int l1 = 0;
                for (int j = 0; j < 5; ++j) {
                    int d = std::abs(int(C5[u][j]) - int(C5[v][j]));
                    if (d > 3) d = 7 - d;
                    l1 += d;
                }
                int ov = OV[l1];
                if (best_ov[id] < 0 || ov < best_ov[id]) best_ov[id] = ov;
            }
        }
        int cnt = 0, sum_ov = 0;
        for (size_t i = 0; i < I.size(); ++i) {
            if (best_ov[i] >= 0) { cnt++; sum_ov += best_ov[i]; }
        }
        return {cnt, sum_ov};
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
    for (int b : ban_list)
        for (int w : W) cnt[diff5(b, w)]++;
    int best = 999999, bt = 0;
    for (int t = 0; t < N5; ++t) {
        if (cnt[t] < best) { best = cnt[t]; bt = t; if (best == 0) break; }
    }
    out_best_t = bt;
    return best;
}

static bool repair_W1(const std::vector<int>& W1_init,
                      const uint8_t ban1[N5], const uint8_t ban3[N5],
                      int target_W1, int steps, std::mt19937_64& rng,
                      std::vector<int>& out_P1, std::vector<int>& out_P3) {
    uint8_t ban_both[N5];
    std::vector<int> allowed;
    allowed.reserve(N5);
    for (int v = 0; v < N5; ++v) {
        ban_both[v] = (ban1[v] && ban3[v]) ? 1 : 0;
        if (!ban_both[v]) allowed.push_back(v);
    }
    State5 st;
    st.clear();
    for (int u : W1_init) if (!ban_both[u]) st.add_fast(u);
    for (int v : allowed) if (!st.in_I[v] && st.hit[v] == 0) st.add_fast(v);
    if (int(st.I.size()) >= target_W1) {
        out_P1.clear(); out_P3.clear();
        for (int u : st.I) { if (!ban1[u]) out_P1.push_back(u); else out_P3.push_back(u); }
        return true;
    }
    while (int(st.I.size()) < target_W1) {
        int bh = 999; std::vector<int> cs;
        for (int v : allowed) if (!st.in_I[v]) {
            int h = st.hit[v];
            if (h < bh) { bh = h; cs.clear(); cs.push_back(v); }
            else if (h == bh && cs.size() < 64) cs.push_back(v);
        }
        if (cs.empty()) return false;
        st.add_fast(cs[rng() % cs.size()]);
    }
    int C = 0; std::vector<int> conf, pool;
    auto rebuild = [&]() {
        C = 0; conf.clear(); pool.clear();
        for (int u : st.I) if (st.hit[u] > 1) { C += st.hit[u] - 1; conf.push_back(u); }
        C /= 2;
        for (int v : allowed) if (!st.in_I[v] && st.hit[v] <= 1) pool.push_back(v);
        if (pool.size() < 200) for (int v : allowed) if (!st.in_I[v] && st.hit[v] == 2) pool.push_back(v);
    };
    rebuild();
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    for (int s = 0; s < steps; ++s) {
        if (C == 0) {
            out_P1.clear(); out_P3.clear();
            for (int u : st.I) { if (!ban1[u]) out_P1.push_back(u); else out_P3.push_back(u); }
            return true;
        }
        if (conf.empty() || pool.size() < 30) rebuild();
        if (C == 0) continue;
        int u = conf[rng() % conf.size()];
        if (st.pos[u] < 0 || st.hit[u] <= 1) { rebuild(); continue; }
        int gain = st.hit[u] - 1;
        st.rem_fast_at(st.pos[u]);
        int bv = -1, bh = 999, psz = int(pool.size());
        for (int k = 0; k < std::min(psz, 48); ++k) {
            int idx = int(rng() % psz), v = pool[idx];
            if (st.in_I[v] || st.hit[v] > 2) { pool[idx] = pool.back(); pool.pop_back(); --psz; if (!psz) break; continue; }
            if (st.hit[v] < bh) { bh = st.hit[v]; bv = v; if (!bh) break; }
        }
        double T = 0.7 * std::pow(0.05, double(s) / double(steps));
        int dC = bh - gain;
        if (bv >= 0 && (dC <= 0 || u01(rng) < std::exp(-double(dC) / T))) {
            st.add_fast(bv); C += dC;
            if (st.hit[bv] > 1) conf.push_back(bv);
            if (!st.in_I[u] && st.hit[u] <= 2) pool.push_back(u);
        } else st.add_fast(u);
        if ((s & 255) == 0) rebuild();
    }
    return false;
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

struct CandW0 {
    int k;
    int ban_sz;
    std::vector<int> W0, P5, P4, P6, P7;
    std::vector<int> ban_list;
    uint8_t ban1[N5], ban3[N5];
};

static std::mutex g_mtx;
static std::atomic<int> g_best_M{3686};
static std::string g_out_dir;

int main(int argc, char** argv) {
    init_c5();
    if (argc < 3) return 1;
    g_out_dir = argv[2];
    double seconds = (argc >= 4) ? std::stod(argv[3]) : 45.0;
    std::vector<int> W0, W1;
    extract_W0_W1(argv[1], W0, W1);

    // Phase 1 (15s, 8 threads): hunt for the highest-k & LOWEST-|ban_list| W_0 in C_7^5!
    std::vector<CandW0> top_cands;
    int global_max_k = 0;
    int global_min_ban = 999999;

    auto t_end_p1 = std::chrono::steady_clock::now() + std::chrono::seconds(15);
    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) {
        ths.emplace_back([&, t]() {
            std::mt19937_64 rng(0xCAFEBABE12345678ULL ^ (uint64_t(t + 1) * 0x9E3779B97F4A7C15ULL));
            State5 st;
            int local_best_k = 0;
            int local_min_ban = 999999;
            std::vector<CandW0> local_top;
            while (std::chrono::steady_clock::now() < t_end_p1) {
                st.load((rng() % 2 == 0) ? W0 : W1);
                auto sc = st.score_swappable();
                int ck = sc.first, cov = sc.second;
                for (int s = 0; s < 500; ++s) {
                    auto prs = st.get_swap_pairs();
                    if (prs.empty()) break;
                    auto pr = prs[rng() % prs.size()];
                    st.rem_at(st.pos[pr.first]);
                    st.add(pr.second);
                    auto nsc = st.score_swappable();
                    int nk = nsc.first, ncov = nsc.second;
                    bool accept = (nk > ck) || (nk == ck && ncov <= cov) ||
                                  (nk >= ck - 1 && (rng() % 3 == 0)) ||
                                  (nk >= ck - 2 && (rng() % 12 == 0));
                    if (accept) {
                        ck = nk; cov = ncov;
                        if (ck > local_best_k) local_best_k = ck;
                        if (ck >= 10 || (ck == 9 && cov < 900)) {
                            // Build best compatible partition minimizing |ban1 & ban3|
                            auto prs2 = st.get_swap_pairs();
                            std::vector<std::vector<int>> partners(367);
                            for (auto& p2 : prs2) partners[st.pos[p2.first]].push_back(p2.second);
                            std::vector<int> sw_ids;
                            for (int i = 0; i < 367; ++i) if (!partners[i].empty()) sw_ids.push_back(i);
                            if (int(sw_ids.size()) >= 9) {
                                // Choose ALL-side-0 if compatible, else greedy split!
                                std::vector<int> P5, P4, P6, P7;
                                for (int id : sw_ids) {
                                    int u = st.I[id];
                                    // Pick partner with largest l1 diff
                                    int best_up = partners[id][0], best_l1 = -1;
                                    for (int up : partners[id]) {
                                        int l1 = 0;
                                        for (int j = 0; j < 5; ++j) {
                                            int d = std::abs(int(C5[u][j]) - int(C5[up][j]));
                                            if (d > 3) d = 7 - d;
                                            l1 += d;
                                        }
                                        if (l1 > best_l1) { best_l1 = l1; best_up = up; }
                                    }
                                    bool f0 = true;
                                    for (int x : P4) if (adj5_eq(best_up, x)) f0 = false;
                                    for (int x : P6) if (adj5_eq(best_up, x)) f0 = false;
                                    for (int x : P7) if (adj5_eq(u, x)) f0 = false;
                                    if (f0) { P5.push_back(u); P4.push_back(best_up); }
                                    else {
                                        bool f1 = true;
                                        for (int x : P7) if (adj5_eq(best_up, x)) f1 = false;
                                        for (int x : P5) if (adj5_eq(best_up, x)) f1 = false;
                                        for (int x : P4) if (adj5_eq(u, x)) f1 = false;
                                        if (f1) { P6.push_back(u); P7.push_back(best_up); }
                                    }
                                }
                                int keff = int(P5.size() + P6.size());
                                if (keff >= 10 || (keff == 9 && cov < 900)) {
                                    CandW0 cw;
                                    cw.k = keff;
                                    std::fill(cw.ban1, cw.ban1 + N5, 0);
                                    std::fill(cw.ban3, cw.ban3 + N5, 0);
                                    for (int u : P5) for (int i = 0; i < DEG5; ++i) cw.ban1[NB5[u][i]] = 1;
                                    for (int u : P7) for (int i = 0; i < DEG5; ++i) cw.ban1[NB5[u][i]] = 1;
                                    for (int u : P4) for (int i = 0; i < DEG5; ++i) cw.ban3[NB5[u][i]] = 1;
                                    for (int u : P6) for (int i = 0; i < DEG5; ++i) cw.ban3[NB5[u][i]] = 1;
                                    int bsz = 0;
                                    for (int v = 0; v < N5; ++v) if (cw.ban1[v] && cw.ban3[v]) ++bsz;
                                    cw.ban_sz = bsz;
                                    if (bsz < local_min_ban) local_min_ban = bsz;
                                    // Keep best by (keff - 0.01*bsz)!
                                    if (local_top.size() < 4 ||
                                        keff > local_top.back().k ||
                                        (keff == local_top.back().k && bsz < local_top.back().ban_sz)) {
                                        cw.W0 = st.I; cw.P5 = P5; cw.P4 = P4; cw.P6 = P6; cw.P7 = P7;
                                        for (int v = 0; v < N5; ++v) if (cw.ban1[v] && cw.ban3[v]) cw.ban_list.push_back(v);
                                        local_top.push_back(std::move(cw));
                                        std::sort(local_top.begin(), local_top.end(), [](const CandW0& a, const CandW0& b) {
                                            if (a.k != b.k) return a.k > b.k;
                                            return a.ban_sz < b.ban_sz;
                                        });
                                        if (local_top.size() > 4) local_top.pop_back();
                                    }
                                }
                            }
                        }
                    } else {
                        st.rem_at(st.pos[pr.second]);
                        st.add(pr.first);
                    }
                }
            }
            std::lock_guard<std::mutex> lk(g_mtx);
            if (local_best_k > global_max_k) global_max_k = local_best_k;
            if (local_min_ban < global_min_ban) global_min_ban = local_min_ban;
            for (auto& c : local_top) top_cands.push_back(std::move(c));
        });
    }
    for (auto& th : ths) th.join();

    std::sort(top_cands.begin(), top_cands.end(), [](const CandW0& a, const CandW0& b) {
        if (a.k != b.k) return a.k > b.k;
        return a.ban_sz < b.ban_sz;
    });
    if (top_cands.size() > 16) top_cands.resize(16);
    std::cout << "Phase 1 done: global_max_k=" << global_max_k
              << " global_min_ban=" << global_min_ban
              << " kept=" << top_cands.size() << " top candidates:\n";
    for (size_t i = 0; i < top_cands.size(); ++i) {
        std::cout << "  cand[" << i << "]: k=" << top_cands[i].k
                  << " ban_sz=" << top_cands[i].ban_sz
                  << " P5=" << top_cands[i].P5.size()
                  << " P6=" << top_cands[i].P6.size() << "\n";
    }
    if (top_cands.empty()) return 0;

    // Phase 2: build 240x2 + 240x2 = ALL W0/W1 signed/permuted templates,
    // and sweep ALL 16,807 shifts across our top candidates in parallel!
    std::vector<std::vector<int>> lib;
    auto add_aut = [&](const std::vector<int>& W) {
        std::array<int, 5> p = {0, 1, 2, 3, 4};
        do {
            for (int sg : {0, 1}) {
                std::vector<int> T; T.reserve(367);
                for (int u : W) {
                    std::array<int, 5> a;
                    for (int j = 0; j < 5; ++j) {
                        int val = C5[u][p[j]];
                        a[j] = sg ? ((7 - val) % 7) : val;
                    }
                    T.push_back(enc5(a));
                }
                lib.push_back(std::move(T));
            }
        } while (std::next_permutation(p.begin(), p.end()));
    };
    add_aut(W0);
    add_aut(W1);
    add_aut(top_cands[0].W0);
    std::cout << "Phase 2: sweeping " << lib.size() << " templates x 16,807 shifts = "
              << (lib.size() * 16807) << " exact W1 candidates per cand...\n" << std::flush;

    double p2_sec = std::max(10.0, seconds - 15.0);
    auto t_end_p2 = std::chrono::steady_clock::now() + std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<double>(p2_sec));

    std::vector<std::thread> ths2;
    for (int t = 0; t < 8; ++t) {
        ths2.emplace_back([&, t]() {
            std::mt19937_64 rng(0xDEADBEEF00000000ULL + t);
            int bmiss = 999;
            for (size_t ci = 0; ci < top_cands.size(); ++ci) {
                const auto& cw = top_cands[ci];
                for (size_t li = t; li < lib.size(); li += 8) {
                    if (std::chrono::steady_clock::now() >= t_end_p2) return;
                    int bt = 0;
                    int miss = best_translation_of(lib[li], cw.ban_list, bt);
                    if (miss < bmiss) bmiss = miss;
                    int M_direct = 3670 + 2 * cw.k - 2 * miss;
                    if (M_direct > g_best_M.load()) {
                        std::vector<int> P1, P3;
                        for (int w : lib[li]) {
                            int sw = add5(w, bt);
                            if (cw.ban1[sw] && cw.ban3[sw]) continue;
                            if (!cw.ban1[sw]) P1.push_back(sw);
                            else P3.push_back(sw);
                        }
                        auto pts = assemble_7d(cw.W0, cw.P5, cw.P4, cw.P6, cw.P7, P1, P3);
                        int Mr = int(pts.size());
                        std::string fn = g_out_dir + "/witness_record_d7_M" + std::to_string(Mr) + ".txt";
                        if (verify_and_save_7d(fn, pts)) {
                            std::lock_guard<std::mutex> lk(g_mtx);
                            if (Mr > g_best_M.load()) g_best_M.store(Mr);
                            std::cout << "!!! [DIRECT] VERIFIED NEW RECORD M=" << Mr
                                      << " (cand=" << ci << " k=" << cw.k << " miss=" << miss
                                      << " lib=" << li << " t=" << bt
                                      << " rate=" << std::setprecision(12) << std::pow(double(Mr), 1.0/7.0)
                                      << ") -> " << fn << std::endl;
                        }
                    }
                    // If miss is small enough that fixing 1 vertex breaks the record -> repair!
                    int target_W1 = 367 - (cw.k - 9); // need M >= 3688!
                    if (target_W1 <= 367 && miss <= (367 - target_W1) + 4) {
                        std::vector<int> W1_sh; W1_sh.reserve(367);
                        for (int w : lib[li]) W1_sh.push_back(add5(w, bt));
                        std::vector<int> P1, P3;
                        if (repair_W1(W1_sh, cw.ban1, cw.ban3, target_W1, 20000, rng, P1, P3)) {
                            auto pts = assemble_7d(cw.W0, cw.P5, cw.P4, cw.P6, cw.P7, P1, P3);
                            int Mr = int(pts.size());
                            if (Mr > g_best_M.load()) {
                                std::string fn = g_out_dir + "/witness_record_d7_M" + std::to_string(Mr) + ".txt";
                                if (verify_and_save_7d(fn, pts)) {
                                    std::lock_guard<std::mutex> lk(g_mtx);
                                    if (Mr > g_best_M.load()) g_best_M.store(Mr);
                                    std::cout << "!!! [REPAIRED] VERIFIED NEW RECORD M=" << Mr
                                              << " (cand=" << ci << " k=" << cw.k << " init_miss=" << miss
                                              << " W1=" << target_W1
                                              << " rate=" << std::setprecision(12) << std::pow(double(Mr), 1.0/7.0)
                                              << ") -> " << fn << std::endl;
                                }
                            }
                        }
                    }
                }
            }
            std::lock_guard<std::mutex> lk(g_mtx);
            std::cout << "[p2 t" << t << "] best_miss=" << bmiss << std::endl;
        });
    }
    for (auto& th : ths2) th.join();

    std::cout << "DONE. Best M=" << g_best_M.load() << std::endl;
    return 0;
}
