// Coupled (W0, W1) plateau-walk + exact-translation SA in C_7^5 targeting M >= 3,688 in C_7^7.
// Starts directly from witness_wa_c2_d7_from3686.txt's exact (W0, W1) decomposition!
//
// Objective at each state (W0, W1):
//   Pick all 1-hit swap pairs (u, u') of W0 (u in W0, hit_W0[u']==1, u' not in W0).
//   Partition compatible subset into (P5, P4) and (P6, P7) so:
//     - P4 independent, non-adj to P6; P7 independent, non-adj to P5.
//   Let ban1 = N[P5 U P7], ban3 = N[P4 U P6], ban_both = ban1 & ban3.
//   Exact valid 7D size is:
//     M = 8*|W0| + 2*(|W1| - |W1 cap ban_both|) + 2*(|P5| + |P6|)
//       = 3670 + 2*(k - miss)!
//   So we directly perform 1-out/1-in plateau swaps in W0 AND in W1 (plus
//   W1's exact ban-eviction swaps!) to push (k - miss) from 8 -> 9, 10, 11...!
//   Even MORE: we check the best shift (W1 + t) against ban_both too!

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
    void get_swap_pairs(std::vector<std::pair<int,int>>& out) const {
        out.clear();
        for (int v = 0; v < N5; ++v)
            if (hit[v] == 1 && !in_I[v]) out.push_back({I[xor_id[v]], v});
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

static std::mutex g_mtx;
static std::atomic<int> g_best_M{3686};
static std::string g_out_dir;

struct EvalOut {
    int k = 0;
    int miss = 0;
    int M = 0;
    int best_t = 0;
    std::vector<int> P5, P4, P6, P7;
    uint8_t ban1[N5], ban3[N5];
};

// Score (W0, W1): assign each swap pair (u, u') of W0 to the side where it creates
// the fewest conflicts with W1!
static void eval_coupled(const State5& st0, const State5& st1,
                         const std::vector<std::pair<int,int>>& prs0,
                         EvalOut& out) {
    // Group unique u with their best partner u'
    // First compute exact cost of putting (u, u') on side 0 vs side 1 w.r.t. current W1!
    // Side 0: P5=u (must avoid P1), P4=u' (must avoid P3).
    // Side 1: P6=u (must avoid P3), P7=u' (must avoid P1).
    out.P5.clear(); out.P4.clear(); out.P6.clear(); out.P7.clear();
    uint8_t used[512] = {};
    // Note: if st1 has 0 overlap with N[u] cap N[u'], it's FREE on side 0!
    // Quick check: just greedily place each unique u on the side with fewer new W1 hits!
    for (auto& pr : prs0) {
        int u = pr.first, up = pr.second;
        int id = st0.pos[u];
        if (used[id]) continue;
        used[id] = 1;
        bool f0 = true, f1 = true;
        for (int x : out.P4) if (adj5_eq(up, x)) { f0 = false; break; }
        if (f0) for (int x : out.P6) if (adj5_eq(up, x)) { f0 = false; break; }
        if (f0) for (int x : out.P7) if (adj5_eq(u, x)) { f0 = false; break; }
        for (int x : out.P7) if (adj5_eq(up, x)) { f1 = false; break; }
        if (f1) for (int x : out.P5) if (adj5_eq(up, x)) { f1 = false; break; }
        if (f1) for (int x : out.P4) if (adj5_eq(u, x)) { f1 = false; break; }
        if (!f0 && !f1) continue;
        int side = 0;
        if (f0 && f1) {
            // Check st1.hit[u] and st1.hit[up] (rough proxy for side conflicts in W1!)
            // Also prefer putting pair on side with fewer shared N[u] cap N[up] cap W1
            int c0 = 0, c1 = 0;
            for (int w : st1.I) {
                bool hu = adj5_eq(u, w), hup = adj5_eq(up, w);
                if (hu && hup) { c0 += 10; c1 += 10; }
                else if (hu) { c0 += 1; }
                else if (hup) { c1 += 1; }
            }
            side = (c0 <= c1) ? 0 : 1;
        } else side = f0 ? 0 : 1;
        if (side == 0) { out.P5.push_back(u); out.P4.push_back(up); }
        else { out.P6.push_back(u); out.P7.push_back(up); }
    }
    out.k = int(out.P5.size() + out.P6.size());
    std::fill(out.ban1, out.ban1 + N5, 0);
    std::fill(out.ban3, out.ban3 + N5, 0);
    for (int u : out.P5) for (int i = 0; i < DEG5; ++i) out.ban1[NB5[u][i]] = 1;
    for (int u : out.P7) for (int i = 0; i < DEG5; ++i) out.ban1[NB5[u][i]] = 1;
    for (int u : out.P4) for (int i = 0; i < DEG5; ++i) out.ban3[NB5[u][i]] = 1;
    for (int u : out.P6) for (int i = 0; i < DEG5; ++i) out.ban3[NB5[u][i]] = 1;
    int miss = 0;
    for (int w : st1.I) if (out.ban1[w] && out.ban3[w]) ++miss;
    out.miss = miss;
    out.best_t = 0;
    out.M = 3670 + 2 * out.k - 2 * out.miss;
}

static void check_all_shifts(const State5& st0, const State5& st1, EvalOut& ev, int tid) {
    // Only call when ev.k >= 9! Checks ALL 16,807 shifts of st1.I against ban1 & ban3!
    uint16_t cnt[N5] = {};
    for (int v = 0; v < N5; ++v) {
        if (ev.ban1[v] && ev.ban3[v]) {
            for (int w : st1.I) cnt[diff5(v, w)]++;
        }
    }
    int best = 999999, bt = 0;
    for (int t = 0; t < N5; ++t) {
        if (cnt[t] < best) { best = cnt[t]; bt = t; if (!best) break; }
    }
    int M_sh = 3670 + 2 * ev.k - 2 * best;
    if (M_sh > ev.M) {
        ev.M = M_sh;
        ev.miss = best;
        ev.best_t = bt;
    }
    if (ev.M > g_best_M.load()) {
        std::vector<int> P1, P3;
        for (int w : st1.I) {
            int sw = add5(w, ev.best_t);
            if (ev.ban1[sw] && ev.ban3[sw]) continue;
            if (!ev.ban1[sw]) P1.push_back(sw);
            else P3.push_back(sw);
        }
        auto pts = assemble_7d(st0.I, ev.P5, ev.P4, ev.P6, ev.P7, P1, P3);
        int Mr = int(pts.size());
        if (Mr > g_best_M.load()) {
            std::string fn = g_out_dir + "/witness_coupled_d7_M" + std::to_string(Mr) + ".txt";
            if (verify_and_save_7d(fn, pts)) {
                std::lock_guard<std::mutex> lk(g_mtx);
                if (Mr > g_best_M.load()) g_best_M.store(Mr);
                std::cout << "!!! [coupled t" << tid << "] EXACT VERIFIED NEW RECORD M=" << Mr
                          << " (k=" << ev.k << " miss=" << ev.miss
                          << " P5=" << ev.P5.size() << " P6=" << ev.P6.size()
                          << " W1_used=" << (P1.size() + P3.size())
                          << " t=" << ev.best_t
                          << " rate=" << std::setprecision(12) << std::pow(double(Mr), 1.0/7.0)
                          << ") -> " << fn << std::endl;
            }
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

int main(int argc, char** argv) {
    init_c5();
    if (argc < 3) return 1;
    g_out_dir = argv[2];
    double seconds = (argc >= 4) ? std::stod(argv[3]) : 60.0;
    std::vector<int> W0_seed, W1_seed;
    extract_W0_W1(argv[1], W0_seed, W1_seed);
    std::cout << "Coupled SA starting from |W0|=" << W0_seed.size()
              << " |W1|=" << W1_seed.size() << " for " << seconds << "s (8 threads)..." << std::endl;

    auto deadline = std::chrono::steady_clock::now() + std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<double>(seconds));
    std::vector<std::thread> ths;
    for (int t = 0; t < 8; ++t) {
        ths.emplace_back([&, t]() {
            std::mt19937_64 rng(0x9876543210FEDCBAULL ^ (uint64_t(t + 1) * 0x9E3779B97F4A7C15ULL));
            State5 st0, st1;
            std::vector<std::pair<int,int>> prs0, prs1;
            EvalOut ev, nev;
            std::uniform_real_distribution<double> u01(0.0, 1.0);

            int best_score_t = -999999;
            int best_k_t = 0;
            uint64_t steps = 0;
            int restarts = 0;

            while (std::chrono::steady_clock::now() < deadline) {
                ++restarts;
                if (t % 2 == 0) { st0.load(W0_seed); st1.load(W1_seed); }
                else { st0.load(W1_seed); st1.load(W0_seed); }
                // Randomize shift of W1 on restarts > 1
                if (restarts > 1) {
                    int rt = int(rng() % N5);
                    std::vector<int> tmp; tmp.reserve(367);
                    for (int w : st1.I) tmp.push_back(add5(w, rt));
                    st1.load(tmp);
                }

                st0.get_swap_pairs(prs0);
                eval_coupled(st0, st1, prs0, ev);
                int cur_obj = ev.k - ev.miss; // want >= 9!

                int run_steps = 8000;
                for (int s = 0; s < run_steps; ++s) {
                    ++steps;
                    if ((s & 255) == 0 && std::chrono::steady_clock::now() >= deadline) break;

                    // Pick move: 60% swap in W0, 40% swap in W1 (biased to evict banned!)
                    bool move_w0 = (rng() % 5 < 3);
                    if (move_w0) {
                        st0.get_swap_pairs(prs0);
                        if (prs0.empty()) continue;
                        auto pr = prs0[rng() % prs0.size()];
                        st0.rem_at(st0.pos[pr.first]);
                        st0.add(pr.second);
                        st0.get_swap_pairs(prs0);
                        eval_coupled(st0, st1, prs0, nev);
                        int nobj = nev.k - nev.miss;
                        // Slight bonus for higher k (so we reach k=9,10,11!)
                        double score_old = ev.k * 1.15 - ev.miss;
                        double score_new = nev.k * 1.15 - nev.miss;
                        double T = 1.2 * std::pow(0.1, double(s) / double(run_steps));
                        if (score_new >= score_old || u01(rng) < std::exp((score_new - score_old) / T)) {
                            ev = std::move(nev);
                            cur_obj = nobj;
                            if (ev.k > best_k_t) best_k_t = ev.k;
                            if (cur_obj > best_score_t) best_score_t = cur_obj;
                            if (ev.k >= 9 && (ev.M >= g_best_M.load() - 2 || (s % 25 == 0))) {
                                check_all_shifts(st0, st1, ev, t);
                            }
                        } else {
                            st0.rem_at(st0.pos[pr.second]);
                            st0.add(pr.first);
                        }
                    } else {
                        st1.get_swap_pairs(prs1);
                        if (prs1.empty()) continue;
                        // Prefer swapping a vertex currently in ban1 & ban3!
                        int pick_i = int(rng() % prs1.size());
                        for (size_t i = 0; i < prs1.size(); ++i) {
                            if (ev.ban1[prs1[i].first] && ev.ban3[prs1[i].first]) { pick_i = int(i); break; }
                        }
                        auto pr = prs1[pick_i];
                        st1.rem_at(st1.pos[pr.first]);
                        st1.add(pr.second);
                        int nmiss = 0;
                        for (int w : st1.I) if (ev.ban1[w] && ev.ban3[w]) ++nmiss;
                        double T = 0.8 * std::pow(0.08, double(s) / double(run_steps));
                        if (nmiss <= ev.miss || u01(rng) < std::exp(double(ev.miss - nmiss) / T)) {
                            ev.miss = nmiss;
                            ev.M = 3670 + 2 * ev.k - 2 * ev.miss;
                            cur_obj = ev.k - ev.miss;
                            if (cur_obj > best_score_t) best_score_t = cur_obj;
                            if (ev.M > g_best_M.load()) {
                                check_all_shifts(st0, st1, ev, t);
                            } else if (ev.k >= 9 && (s % 40 == 0)) {
                                check_all_shifts(st0, st1, ev, t);
                            }
                        } else {
                            st1.rem_at(st1.pos[pr.second]);
                            st1.add(pr.first);
                        }
                    }
                }
            }
            std::lock_guard<std::mutex> lk(g_mtx);
            std::cout << "[coupled t" << t << "] restarts=" << restarts
                      << " steps=" << steps << " max_k=" << best_k_t
                      << " best(k-miss)=" << best_score_t
                      << " (M=" << (3670 + 2 * best_score_t) << ")" << std::endl;
        });
    }
    for (auto& th : ths) th.join();
    std::cout << "DONE. Best M=" << g_best_M.load() << std::endl;
    return 0;
}
