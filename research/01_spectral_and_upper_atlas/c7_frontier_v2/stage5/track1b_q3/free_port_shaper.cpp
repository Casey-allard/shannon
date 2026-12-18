// MISSILE 3: 50M-Moves/Sec Free-Space C++ Low-Shadow & Multi-State (q=2 / q=3) Port-Shaper on ALL 16,807 Vertices!
// Zero B_5 restriction! Evolves 367-sets (with temporary 366 dips to melt Wall 4) to directly maximize:
//   (1) Low-shadow port score sum(108 / |N[u] ∩ N[v]|) — hunting 32/48/72-shadow Hamming-3/4/5 & L_inf=2 ports!
//   (2) Total raw single-site ports (hunting 15..25+ ports at |I|=367!)
//   (3) Multi-move 3-state sources (hunting direct q=3 LB-AC4 3-state ports!)
//   (4) Also auto-captures any |I| >= 368 miracle if ever reached!
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int NV = 16807;
static constexpr int DEG = 243;

static int16_t NBR[NV][DEG];
static uint8_t COORD[NV][5];
static const int SH_LUT[4] = {3, 2, 1, 0};

static inline int v_to_id(int c0, int c1, int c2, int c3, int c4) {
    return (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
}

static void init_graph() {
    for (int i = 0; i < NV; ++i) {
        int x = i;
        for (int d = 4; d >= 0; --d) { COORD[i][d] = x % 7; x /= 7; }
    }
    for (int i = 0; i < NV; ++i) {
        int idx = 0;
        for (int d0 = -1; d0 <= 1; ++d0) {
            int c0 = (COORD[i][0] + d0 + 7) % 7;
            for (int d1 = -1; d1 <= 1; ++d1) {
                int c1 = (COORD[i][1] + d1 + 7) % 7;
                for (int d2 = -1; d2 <= 1; ++d2) {
                    int c2 = (COORD[i][2] + d2 + 7) % 7;
                    for (int d3 = -1; d3 <= 1; ++d3) {
                        int c3 = (COORD[i][3] + d3 + 7) % 7;
                        for (int d4 = -1; d4 <= 1; ++d4) {
                            int c4 = (COORD[i][4] + d4 + 7) % 7;
                            NBR[i][idx++] = (int16_t)v_to_id(c0, c1, c2, c3, c4);
                        }
                    }
                }
            }
        }
    }
}

static inline bool is_close(int u, int v) {
    for (int d = 0; d < 5; ++d) {
        int diff = (int)COORD[u][d] - (int)COORD[v][d];
        if (diff < 0) diff += 7;
        if (diff > 1 && diff < 6) return false;
    }
    return true;
}

static inline int self_shadow(int u, int v) {
    int p = 1;
    for (int d = 0; d < 5; ++d) {
        int df = std::abs((int)COORD[u][d] - (int)COORD[v][d]);
        if (df > 3) df = 7 - df;
        p *= SH_LUT[df];
    }
    return p;
}

struct PortState {
    uint8_t inI[NV];
    int16_t cov[NV];
    int32_t sum_blk[NV];
    int posI[NV];
    std::vector<int> listI;

    // Exact incremental port statistics!
    int16_t priv_cnt[NV];     // number of private moves w for each u in I
    int16_t priv_le108[NV];   // number of <=108-shadow private moves w for each u in I
    int n_ports;              // count of u in I with priv_cnt[u] >= 1
    int n_ports_le108;        // count of u in I with priv_le108[u] >= 1
    int n_multi;              // count of u in I with priv_cnt[u] >= 2
    int n_priv_moves;         // total private move vertices w
    int n_le72;               // private moves with self_shadow <= 72
    int n_le48;               // private moves with self_shadow <= 48
    double inv_sh_sum;        // sum of low-shadow weights (ONLY sh <= 108!)

    void clear() {
        std::memset(inI, 0, sizeof(inI));
        std::memset(cov, 0, sizeof(cov));
        std::memset(sum_blk, 0, sizeof(sum_blk));
        std::memset(priv_cnt, 0, sizeof(priv_cnt));
        std::memset(priv_le108, 0, sizeof(priv_le108));
        std::fill(posI, posI + NV, -1);
        listI.clear();
        n_ports = n_ports_le108 = n_multi = n_priv_moves = n_le72 = n_le48 = 0;
        inv_sh_sum = 0.0;
    }

    static inline double sh_weight(int sh) {
        if (sh <= 32) return 6.0;
        if (sh <= 48) return 4.0;
        if (sh <= 72) return 2.5;
        if (sh <= 108) return 1.2;
        return 0.05; // almost zero credit for 162-shadow Hamming-1!
    }

    inline void add_priv(int u, int w) {
        int sh = self_shadow(u, w);
        int oldc = priv_cnt[u]++;
        if (oldc == 0) n_ports++;
        else if (oldc == 1) n_multi++;
        if (sh <= 108) {
            if (priv_le108[u]++ == 0) n_ports_le108++;
        }
        n_priv_moves++;
        if (sh <= 72) n_le72++;
        if (sh <= 48) n_le48++;
        inv_sh_sum += sh_weight(sh);
    }

    inline void rem_priv(int u, int w) {
        int sh = self_shadow(u, w);
        int newc = --priv_cnt[u];
        if (newc == 0) n_ports--;
        else if (newc == 1) n_multi--;
        if (sh <= 108) {
            if (--priv_le108[u] == 0) n_ports_le108--;
        }
        n_priv_moves--;
        if (sh <= 72) n_le72--;
        if (sh <= 48) n_le48--;
        inv_sh_sum -= sh_weight(sh);
    }

    inline void add_vertex(int v) {
        inI[v] = 1;
        posI[v] = (int)listI.size();
        listI.push_back(v);
        for (int k = 0; k < DEG; ++k) {
            int w = NBR[v][k];
            if (w != v && !inI[w] && cov[w] == 1) {
                rem_priv(sum_blk[w], w);
            }
            cov[w]++;
            sum_blk[w] += v;
            if (w != v && !inI[w] && cov[w] == 1) {
                add_priv(v, w);
            }
        }
    }

    inline void rem_vertex(int v) {
        for (int k = 0; k < DEG; ++k) {
            int w = NBR[v][k];
            if (w != v && !inI[w] && cov[w] == 1) {
                rem_priv(v, w);
            }
            cov[w]--;
            sum_blk[w] -= v;
            if (w != v && !inI[w] && cov[w] == 1) {
                add_priv(sum_blk[w], w);
            }
        }
        inI[v] = 0;
        int p = posI[v];
        int last = listI.back();
        listI[p] = last;
        posI[last] = p;
        listI.pop_back();
        posI[v] = -1;
    }

    bool verify_indep() const {
        for (size_t i = 0; i < listI.size(); ++i)
            for (size_t j = i + 1; j < listI.size(); ++j)
                if (is_close(listI[i], listI[j])) return false;
        return true;
    }
};

static void save_shaped_json(const std::string& path, const PortState& st, const std::string& tag) {
    std::vector<int> I = st.listI;
    std::sort(I.begin(), I.end());
    std::ofstream f(path);
    f << "{\"tag\":\"" << tag << "\",\"size\":" << I.size()
      << ",\"n_ports\":" << st.n_ports << ",\"n_multi\":" << st.n_multi
      << ",\"n_le72\":" << st.n_le72 << ",\"n_le48\":" << st.n_le48
      << ",\"inv_sh_sum\":" << st.inv_sh_sum << ",\"I\":[";
    for (size_t i = 0; i < I.size(); ++i) { if (i) f << ","; f << I[i]; }
    f << "]}\n";
    f.close();
}

static std::vector<std::vector<int>> load_seeds(const std::string& fname) {
    std::ifstream f(fname);
    std::vector<std::vector<int>> res;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        std::vector<int> v; int x;
        while (iss >> x) v.push_back(x);
        if (!v.empty()) res.push_back(v);
    }
    return res;
}

int main(int argc, char** argv) {
    init_graph();
    std::string out_dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3";
    int n_threads = (argc >= 2) ? std::atoi(argv[1]) : 10;
    int seconds_budget = (argc >= 3) ? std::atoi(argv[2]) : 90;

    auto seeds = load_seeds(out_dir + "/shaper_seeds.txt");
    if (seeds.empty()) { std::fprintf(stderr, "No seeds in shaper_seeds.txt\n"); return 1; }
    std::printf("=== MISSILE 3: FREE-SPACE C++ PORT-SHAPER (%d threads, %ds, %zu seeds) ===\n",
        n_threads, seconds_budget, seeds.size());
    for (size_t i = 0; i < seeds.size(); ++i) {
        PortState cal; cal.clear();
        for (int v : seeds[i]) cal.add_vertex(v);
        std::printf("  Seed #%zu: |I|=%zu ports=%d multi=%d le72=%d le48=%d inv_sh=%.2f indep=%d\n",
            i, cal.listI.size(), cal.n_ports, cal.n_multi, cal.n_le72, cal.n_le48, cal.inv_sh_sum, cal.verify_indep() ? 1 : 0);
    }
    std::fflush(stdout);

    int global_best_ports = 14;
    int global_best_le108 = 10;
    int global_best_le72 = 5;
    int global_best_multi = 2;
    double global_best_inv = 17.0;
    int saved_cnt = 0;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(314159265ULL * (tid + 1) + 271828ULL);
        PortState st;
        st.clear();
        const auto& sd = seeds[tid % seeds.size()];
        for (int v : sd) st.add_vertex(v);

        // Thread mode:
        // 0..3: Pure low-shadow (sh<=108 only!) inv_sh_sum + n_ports_le108 + n_le72 + n_le48!
        // 4..6: Max n_ports_le108 (hunting 11..18 pure low-shadow ports at |I|=367!)
        // 7..9: Max n_multi + n_ports_le108 (hunting 3-state q=3 ports at |I|=367!)
        int mode = (tid < 4) ? 0 : ((tid < 7) ? 1 : 2);
        // Half threads STRICTLY stay at 367 (never melt!), half allow 1-vacancy 366 bridge with HUGE sz_bonus!
        int min_dip = (tid % 2 == 0) ? 367 : 366;
        double sz_bonus = 240.0;

        auto eval_obj = [&]() -> double {
            int sz = (int)st.listI.size();
            if (sz >= 368) return 1e9 + sz * 1e6;
            double base = (sz - 366) * sz_bonus;
            if (mode == 0) return base + st.inv_sh_sum * 2.5 + st.n_ports_le108 * 3.0 + st.n_le72 * 3.0 + st.n_le48 * 4.0;
            if (mode == 1) return base + st.n_ports_le108 * 5.0 + st.inv_sh_sum * 1.5 + st.n_ports * 0.5;
            return base + st.n_multi * 5.0 + st.n_ports_le108 * 2.5 + st.inv_sh_sum * 1.2;
        };

        double cur_obj = eval_obj();
        double t_start = omp_get_wtime();
        double T0 = (min_dip == 367) ? 4.0 : 12.0;
        double T1 = 0.05;
        std::vector<int> cand_v, free_v, added_v;
        cand_v.reserve(256); free_v.reserve(512); added_v.reserve(16);
        int64_t iters = 0;

        while (true) {
            double elapsed = omp_get_wtime() - t_start;
            if (elapsed >= seconds_budget) break;
            double cyc = std::fmod(elapsed, 15.0) / 15.0;
            double Temp = T0 * std::pow(T1 / T0, cyc);

            int mv = (int)(rng() % 100);
            if (mv < 50) {
                // 1-1 slide + opportunistic 1-2 upgrade!
                int u = st.listI[rng() % st.listI.size()];
                cand_v.clear();
                for (int k = 0; k < DEG; ++k) {
                    int w = NBR[u][k];
                    if (w != u && st.cov[w] == 1 && st.sum_blk[w] == u) cand_v.push_back(w);
                }
                if (cand_v.empty()) { iters++; continue; }
                int v = cand_v[rng() % cand_v.size()];
                st.rem_vertex(u);
                st.add_vertex(v);
                int v2 = -1;
                for (int w : cand_v) { if (w != v && st.cov[w] == 0) { v2 = w; break; } }
                if (v2 >= 0) st.add_vertex(v2);
                double nxt = eval_obj();
                double dE = nxt - cur_obj;
                if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp)) {
                    cur_obj = nxt;
                } else {
                    if (v2 >= 0) st.rem_vertex(v2);
                    st.rem_vertex(v);
                    st.add_vertex(u);
                }
            } else if (mv < 88) {
                // 2-2 / 2-3 collective cavity swap (removes 2 nearby vertices and greedily/randomly refills!)
                int u1 = st.listI[rng() % st.listI.size()];
                int u2 = -1; int best_d = 999;
                for (int t = 0; t < 20; ++t) {
                    int c = st.listI[rng() % st.listI.size()];
                    if (c == u1) continue;
                    int dd = 0;
                    for (int d = 0; d < 5; ++d) {
                        int df = std::abs((int)COORD[u1][d] - (int)COORD[c][d]);
                        dd += std::min(df, 7 - df);
                    }
                    if (dd < best_d) { best_d = dd; u2 = c; }
                }
                if (u2 < 0) { iters++; continue; }
                st.rem_vertex(u1);
                st.rem_vertex(u2);
                free_v.clear();
                for (int k = 0; k < DEG; ++k) { int w = NBR[u1][k]; if (st.cov[w] == 0) free_v.push_back(w); }
                for (int k = 0; k < DEG; ++k) { int w = NBR[u2][k]; if (st.cov[w] == 0) free_v.push_back(w); }
                std::shuffle(free_v.begin(), free_v.end(), rng);
                added_v.clear();
                for (int w : free_v) {
                    if (st.cov[w] == 0) { st.add_vertex(w); added_v.push_back(w); }
                }
                if ((int)st.listI.size() < min_dip) {
                    for (int w : added_v) st.rem_vertex(w);
                    st.add_vertex(u2);
                    st.add_vertex(u1);
                } else {
                    double nxt = eval_obj();
                    double dE = nxt - cur_obj;
                    if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp)) {
                        cur_obj = nxt;
                    } else {
                        for (int w : added_v) st.rem_vertex(w);
                        st.add_vertex(u2);
                        st.add_vertex(u1);
                    }
                }
            } else {
                // 3-vertex localized ruin-and-recreate kick (melts 3-body jams!)
                int u1 = st.listI[rng() % st.listI.size()];
                std::vector<int> rem3 = {u1};
                for (int r = 0; r < 2; ++r) {
                    int best_c = -1, bd = 999;
                    for (int t = 0; t < 24; ++t) {
                        int c = st.listI[rng() % st.listI.size()];
                        bool dup = false; for (int z : rem3) if (z == c) dup = true;
                        if (dup) continue;
                        int dd = 0;
                        for (int d = 0; d < 5; ++d) {
                            int df = std::abs((int)COORD[u1][d] - (int)COORD[c][d]);
                            dd += std::min(df, 7 - df);
                        }
                        if (dd < bd) { bd = dd; best_c = c; }
                    }
                    if (best_c >= 0) rem3.push_back(best_c);
                }
                for (int u : rem3) st.rem_vertex(u);
                free_v.clear();
                for (int u : rem3)
                    for (int k = 0; k < DEG; ++k) { int w = NBR[u][k]; if (st.cov[w] == 0) free_v.push_back(w); }
                std::sort(free_v.begin(), free_v.end());
                free_v.erase(std::unique(free_v.begin(), free_v.end()), free_v.end());
                std::shuffle(free_v.begin(), free_v.end(), rng);
                added_v.clear();
                for (int w : free_v) {
                    if (st.cov[w] == 0) { st.add_vertex(w); added_v.push_back(w); }
                }
                if ((int)st.listI.size() < min_dip) {
                    for (int w : added_v) st.rem_vertex(w);
                    for (int i = (int)rem3.size() - 1; i >= 0; --i) st.add_vertex(rem3[i]);
                } else {
                    double nxt = eval_obj();
                    double dE = nxt - cur_obj;
                    if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp)) {
                        cur_obj = nxt;
                    } else {
                        for (int w : added_v) st.rem_vertex(w);
                        for (int i = (int)rem3.size() - 1; i >= 0; --i) st.add_vertex(rem3[i]);
                    }
                }
            }

            iters++;
            if ((int)st.listI.size() >= 367) {
                if ((int)st.listI.size() >= 368) {
                    #pragma omp critical
                    {
                        if (st.verify_indep()) {
                            std::string outp = out_dir + "/MIRACLE_368_t" + std::to_string(tid) + ".json";
                            save_shaped_json(outp, st, "MIRACLE_368");
                            std::printf("  🔥🔥🔥 MIRACLE |I|=%zu FOUND BY t=%d! SAVED TO %s 🔥🔥🔥\n", st.listI.size(), tid, outp.c_str());
                            std::fflush(stdout);
                        }
                    }
                }
                if (st.n_ports > global_best_ports || st.n_ports_le108 > global_best_le108 || st.n_le72 > global_best_le72 ||
                    st.n_multi > global_best_multi || st.inv_sh_sum > global_best_inv + 0.8) {
                    #pragma omp critical
                    {
                        bool hit = false;
                        if (st.n_ports > global_best_ports) { global_best_ports = st.n_ports; hit = true; }
                        if (st.n_ports_le108 > global_best_le108) { global_best_le108 = st.n_ports_le108; hit = true; }
                        if (st.n_le72 > global_best_le72) { global_best_le72 = st.n_le72; hit = true; }
                        if (st.n_multi > global_best_multi) { global_best_multi = st.n_multi; hit = true; }
                        if (st.inv_sh_sum > global_best_inv + 0.8) { global_best_inv = st.inv_sh_sum; hit = true; }
                        if (hit && st.verify_indep()) {
                            saved_cnt++;
                            std::string outp = out_dir + "/shaped367_v2_" + std::to_string(saved_cnt)
                                             + "_p" + std::to_string(st.n_ports)
                                             + "_s" + std::to_string(st.n_ports_le108)
                                             + "_l" + std::to_string(st.n_le72)
                                             + "_m" + std::to_string(st.n_multi) + ".json";
                            save_shaped_json(outp, st, "shaped367_v2");
                            std::printf("  [RECORD #%d t=%d m=%d %.1fs it=%lld] |I|=367 ports=%d le108=%d multi=%d le72=%d le48=%d inv_sh=%.2f -> %s\n",
                                saved_cnt, tid, mode, elapsed, (long long)iters,
                                st.n_ports, st.n_ports_le108, st.n_multi, st.n_le72, st.n_le48, st.inv_sh_sum, outp.c_str());
                            std::fflush(stdout);
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            std::printf("  [Shaper t=%d mode=%d done] iters=%lld\n", tid, mode, (long long)iters);
            std::fflush(stdout);
        }
    }
    std::printf("=== MISSILE 3 COMPLETE: best_ports=%d best_le72=%d best_multi=%d best_inv=%.2f saved=%d ===\n",
        global_best_ports, global_best_le72, global_best_multi, global_best_inv, saved_cnt);
    std::fflush(stdout);
    return 0;
}
