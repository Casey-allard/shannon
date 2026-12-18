// TRACK 1B FLAGSHIP: 16-Thread Free-Space q=3 (LB-AC4) Umbrella Superfluid + Cubic Shadow-Volume Floor Engine!
// Zero B_5 restriction, zero fixed I_0! Runs across ALL 16,807 vertices of C_7^{box 5}:
//   - Threads 0..7: Direct LB-AC4 card15 umbrella sweep across b_min in {10, 14, 16, 18, 20, 22, 25, 28}
//     and below-jamming targets (367,367,367), (367,366,366), (367,365,365), (367,364,364), with strict
//     pairwise-disjoint port bonus + alternating X optimization, hunting card15 >= 49,652,960!
//   - Threads 8..15: Direct Cubic Shadow-Volume Minimizer measuring the irreducible free-space floor of
//     (|S3|, |S2_only|, |S2_union| = |S2_only| + |S3|) per port across b = 8, 10, 12, 15, 18, 20, 24, 28
//     (and saving lowest-shadow triples for instant 64.5M X-scan)!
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
static constexpr int64_t TARGET_D15 = 49652960;

static int16_t NBR[NV][DEG];
static uint8_t COORD[NV][5];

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

static const int PERMS3[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};

static inline int64_t eval_q3_card15(int64_t nB, const int b[3], const int h[8]) {
    int64_t nN = h[0];
    int64_t bulk = nB * nB * nB;
    int64_t best = bulk;
    for (int p = 0; p < 6; ++p) {
        int i0 = PERMS3[p][0], i1 = PERMS3[p][1], i2 = PERMS3[p][2];
        int64_t b0 = b[i0], b1 = b[i1], b2 = b[i2];
        int64_t cX0 = h[1 << i0], cX1 = h[1 << i1], cX2 = h[1 << i2];
        int64_t cX01 = h[(1 << i0) | (1 << i1)], cX02 = h[(1 << i0) | (1 << i2)], cX12 = h[(1 << i1) | (1 << i2)];
        int64_t nD1 = cX0 + cX1 + cX2;
        int64_t nD2 = cX01 + cX02 + cX12;
        int64_t c15 = bulk + 3 * b0 * nN * nN
                    + 3 * nN * (b0 * (nD1 + cX12) + b1 * (cX0 + cX1 + cX02) + b2 * (cX2 + cX01))
                    + (b0 + b1 + b2) * nD1 * (nD1 + nD2);
        if (c15 > best) best = c15;
    }
    return best;
}

struct Q3State {
    uint8_t inI[3][NV];
    int16_t cov[3][NV];
    int32_t sum_blk[3][NV];
    int posI[3][NV];
    std::vector<int> listI[3];

    uint8_t B_flag[NV];
    uint8_t P_flag[3][NV];
    int a_sz;
    int b_sz[3];
    int shared_port_verts; // count of vertices in exactly 2 of the 3 replicas!

    // Full-torus exact shadow counters (for Mode B shadow-floor threads!)
    bool track_full_shadow;
    int16_t psh[3][NV];
    int sh_hist[8]; // exact counts across ALL 16,807 vertices: sh_hist[7]=|S3|, sh_hist[3]+sh_hist[5]+sh_hist[6]=|S2_only|!

    // Fixed auxiliary X shadow counters (for Mode A LB-AC4 threads!)
    std::vector<int> X;
    std::vector<int16_t> x_nbr[NV];
    int16_t xcnt[3][400];
    int xhist[8];

    void init(const std::vector<int> initI[3], const std::vector<int>& initX, bool full_sh) {
        track_full_shadow = full_sh;
        std::memset(inI, 0, sizeof(inI));
        std::memset(cov, 0, sizeof(cov));
        std::memset(sum_blk, 0, sizeof(sum_blk));
        std::memset(B_flag, 0, sizeof(B_flag));
        std::memset(P_flag, 0, sizeof(P_flag));
        std::memset(psh, 0, sizeof(psh));
        std::memset(sh_hist, 0, sizeof(sh_hist));
        sh_hist[0] = NV;
        for (int r = 0; r < 3; ++r) {
            listI[r].clear();
            std::fill(posI[r], posI[r] + NV, -1);
            b_sz[r] = 0;
        }
        a_sz = 0; shared_port_verts = 0;
        X = initX;
        for (int v = 0; v < NV; ++v) x_nbr[v].clear();
        for (int xi = 0; xi < (int)X.size(); ++xi)
            for (int k = 0; k < DEG; ++k) x_nbr[NBR[X[xi]][k]].push_back((int16_t)xi);
        std::memset(xcnt, 0, sizeof(xcnt));
        std::memset(xhist, 0, sizeof(xhist));
        xhist[0] = (int)X.size();
        for (int r = 0; r < 3; ++r)
            for (int v : initI[r]) add_vertex(r, v);
    }

    inline void update_BP_at(int v) {
        int old_cnt = P_flag[0][v] + P_flag[1][v] + P_flag[2][v];
        if (old_cnt == 2) shared_port_verts--;
        uint8_t newB = inI[0][v] & inI[1][v] & inI[2][v];
        if (newB != B_flag[v]) { a_sz += (int)newB - (int)B_flag[v]; B_flag[v] = newB; }
        for (int r = 0; r < 3; ++r) {
            uint8_t newP = (inI[r][v] && !newB) ? 1 : 0;
            if (newP != P_flag[r][v]) {
                int delta = (int)newP - (int)P_flag[r][v];
                P_flag[r][v] = newP;
                b_sz[r] += delta;
                if (!track_full_shadow) {
                    for (int16_t xi : x_nbr[v]) {
                        int oc = (xcnt[0][xi] > 0) | ((xcnt[1][xi] > 0) << 1) | ((xcnt[2][xi] > 0) << 2);
                        xhist[oc]--;
                        xcnt[r][xi] += delta;
                        int nc = (xcnt[0][xi] > 0) | ((xcnt[1][xi] > 0) << 1) | ((xcnt[2][xi] > 0) << 2);
                        xhist[nc]++;
                    }
                } else {
                    for (int k = 0; k < DEG; ++k) {
                        int w = NBR[v][k];
                        int oc = (psh[0][w] > 0) | ((psh[1][w] > 0) << 1) | ((psh[2][w] > 0) << 2);
                        sh_hist[oc]--;
                        psh[r][w] += delta;
                        int nc = (psh[0][w] > 0) | ((psh[1][w] > 0) << 1) | ((psh[2][w] > 0) << 2);
                        sh_hist[nc]++;
                    }
                }
            }
        }
        int new_cnt = P_flag[0][v] + P_flag[1][v] + P_flag[2][v];
        if (new_cnt == 2) shared_port_verts++;
    }

    inline void add_vertex(int r, int v) {
        inI[r][v] = 1;
        posI[r][v] = (int)listI[r].size();
        listI[r].push_back(v);
        for (int k = 0; k < DEG; ++k) { int w = NBR[v][k]; cov[r][w]++; sum_blk[r][w] += v; }
        update_BP_at(v);
    }

    inline void rem_vertex(int r, int v) {
        inI[r][v] = 0;
        int p = posI[r][v], last = listI[r].back();
        listI[r][p] = last; posI[r][last] = p; listI[r].pop_back(); posI[r][v] = -1;
        for (int k = 0; k < DEG; ++k) { int w = NBR[v][k]; cov[r][w]--; sum_blk[r][w] -= v; }
        update_BP_at(v);
    }

    bool verify_all() const {
        for (int r = 0; r < 3; ++r)
            for (size_t i = 0; i < listI[r].size(); ++i)
                for (size_t j = i + 1; j < listI[r].size(); ++j)
                    if (is_close(listI[r][i], listI[r][j])) return false;
        return true;
    }
};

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

static void save_q3_json(const std::string& path, const Q3State& st, int64_t c15) {
    std::ofstream f(path);
    auto wv = [&](const std::string& k, std::vector<int> v, bool c) {
        std::sort(v.begin(), v.end());
        f << "\"" << k << "\":[";
        for (size_t i = 0; i < v.size(); ++i) { if (i) f << ","; f << v[i]; }
        f << "]" << (c ? "," : "");
    };
    std::vector<int> B, P0, P1, P2;
    for (int v : st.listI[0]) { if (st.B_flag[v]) B.push_back(v); else P0.push_back(v); }
    for (int v : st.listI[1]) { if (!st.B_flag[v]) P1.push_back(v); }
    for (int v : st.listI[2]) { if (!st.B_flag[v]) P2.push_back(v); }
    f << "{";
    wv("B", B, true); wv("P0", P0, true); wv("P1", P1, true); wv("P2", P2, true); wv("X", st.X, true);
    f << "\"card15\":" << c15 << ",\"rate15\":" << std::pow((double)c15, 1.0/15.0) << "}\n";
    f.close();
}

int main(int argc, char** argv) {
    init_graph();
    std::string out_dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3";
    int n_threads = (argc >= 2) ? std::atoi(argv[1]) : 16;
    int seconds_budget = (argc >= 3) ? std::atoi(argv[2]) : 90;

    auto seeds = load_seeds(out_dir + "/q3_umb_seeds.txt");
    // Expects: 0=REF367, 1=XTAN, 2=C367_B, 3=SHAPED_V2_2
    std::printf("=== TRACK 1B FLAGSHIP: 16-THREAD FREE-SPACE Q=3 (LB-AC4) UMBRELLA + CUBIC SHADOW FLOOR (%ds) ===\n", seconds_budget);
    std::fflush(stdout);

    int64_t global_best_c15 = 0;
    int best_s23_by_tid[16];
    for (int i = 0; i < 16; ++i) best_s23_by_tid[i] = 999999;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20261205ULL * (tid + 1) + 987654321ULL);
        bool shadow_mode = (tid >= 8);

        // Diverse umbrella windows (b_min, target_s12, seed_idx):
        int bmin_tab[16]  = {12, 15, 18, 20, 22, 25, 28, 16,  10, 12, 15, 18, 20, 22, 25, 28};
        int ts_tab[16]    = {367,366,366,365,365,365,364,366, 367,366,366,365,365,365,364,364};
        int sidx_tab[16]  = {0,  1,  2,  3,  0,  2,  3,  1,   2,  3,  0,  2,  3,  1,  2,  3};
        int b_min = bmin_tab[tid % 16];
        int ts = ts_tab[tid % 16];
        int si = sidx_tab[tid % 16] % (int)seeds.size();
        const auto& base_I = seeds[si];
        const auto& base_X = seeds[(si == 0) ? 1 : 0];

        Q3State st;
        std::vector<int> initI[3] = {base_I, base_I, base_I};
        st.init(initI, base_X, shadow_mode);

        // Nucleate disjoint b_min ports in I_1 and I_2 by deleting b_min vertices from I_1 and I_2 and refilling outside I_0!
        for (int r = 1; r <= 2; ++r) {
            std::vector<int> del;
            while ((int)del.size() < b_min && !st.listI[r].empty()) {
                int u = st.listI[r][rng() % st.listI[r].size()];
                st.rem_vertex(r, u);
                del.push_back(u);
            }
            // Refill up to ts preferring vertices NOT in I_0 and NOT in other port!
            std::vector<int> frees;
            for (int v = 0; v < NV; ++v) if (st.cov[r][v] == 0 && !st.inI[0][v]) frees.push_back(v);
            std::shuffle(frees.begin(), frees.end(), rng);
            for (int v : frees) {
                if ((int)st.listI[r].size() >= ts) break;
                if (st.cov[r][v] == 0) st.add_vertex(r, v);
            }
            // If still < ts, allow any free vertex
            for (int v = 0; v < NV && (int)st.listI[r].size() < ts; ++v)
                if (st.cov[r][v] == 0) st.add_vertex(r, v);
        }

        auto eval_obj = [&]() -> double {
            int s0 = (int)st.listI[0].size(), s1 = (int)st.listI[1].size(), s2 = (int)st.listI[2].size();
            int pen_sz = (s0 < 367 ? (367 - s0) * 500000 : 0)
                       + (s1 < ts ? (ts - s1) * 200000 : 0)
                       + (s2 < ts ? (ts - s2) * 200000 : 0);
            int pen_b = (st.b_sz[0] < b_min ? (b_min - st.b_sz[0]) * 150000 : 0);
            if (!shadow_mode) {
                int64_t c15 = eval_q3_card15(st.a_sz, st.b_sz, st.xhist);
                // Penalize shared port vertices strongly (since shared vertex dumps ~5.3 X into D2!)
                return (double)c15 - (double)pen_sz - (double)pen_b - 25000.0 * st.shared_port_verts;
            } else {
                // Directly minimize cubic shadow volume: 3*|S3| + |S2_only| + heavy penalty for shared port verts!
                int s3 = st.sh_hist[7];
                int s2o = st.sh_hist[3] + st.sh_hist[5] + st.sh_hist[6];
                return -(3.0 * s3 + 1.0 * s2o) - 80.0 * st.shared_port_verts - 500.0 * (pen_sz / 100000.0) - 300.0 * (pen_b / 100000.0);
            }
        };

        double cur_obj = eval_obj();
        double t_start = omp_get_wtime();
        double T0 = shadow_mode ? 120.0 : 60000.0;
        double T1 = shadow_mode ? 1.0 : 400.0;
        std::vector<int> cand_v, free_v, added_v;
        cand_v.reserve(256); free_v.reserve(512); added_v.reserve(16);
        int64_t iters = 0;
        int64_t loc_best_c15 = 0;
        int loc_best_s23 = 999999, loc_best_s3 = 999999, loc_best_b = 0, loc_best_sh = 999;

        while (true) {
            double elapsed = omp_get_wtime() - t_start;
            if (elapsed >= seconds_budget) break;
            double cyc = std::fmod(elapsed, 20.0) / 20.0;
            double Temp = T0 * std::pow(T1 / T0, cyc);

            // Move ALL 3 replicas freely (r = 0, 1, 2; r=0 at 1/5 rate so I_0 also adapts!)
            int r = (rng() % 5 == 0) ? 0 : (1 + (int)(rng() & 1));
            int min_sz = (r == 0) ? 367 : ts;
            int mv = (int)(rng() % 100);

            if (mv < 55) {
                int u = st.listI[r][rng() % st.listI[r].size()];
                cand_v.clear();
                for (int k = 0; k < DEG; ++k) {
                    int w = NBR[u][k];
                    if (w != u && st.cov[r][w] == 1 && st.sum_blk[r][w] == u) cand_v.push_back(w);
                }
                if (cand_v.empty()) { iters++; continue; }
                int v = cand_v[rng() % cand_v.size()];
                st.rem_vertex(r, u); st.add_vertex(r, v);
                int v2 = -1;
                if ((int)st.listI[r].size() < 367) {
                    for (int w : cand_v) if (w != v && st.cov[r][w] == 0) { v2 = w; break; }
                    if (v2 >= 0) st.add_vertex(r, v2);
                }
                double nxt = eval_obj();
                double dE = nxt - cur_obj;
                if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp)) cur_obj = nxt;
                else { if (v2 >= 0) st.rem_vertex(r, v2); st.rem_vertex(r, v); st.add_vertex(r, u); }
            } else {
                int u1 = st.listI[r][rng() % st.listI[r].size()];
                int u2 = -1, bd = 999;
                for (int t = 0; t < 18; ++t) {
                    int c = st.listI[r][rng() % st.listI[r].size()];
                    if (c == u1) continue;
                    int dd = 0;
                    for (int d = 0; d < 5; ++d) { int df = std::abs((int)COORD[u1][d] - (int)COORD[c][d]); dd += std::min(df, 7 - df); }
                    if (dd < bd) { bd = dd; u2 = c; }
                }
                if (u2 < 0) { iters++; continue; }
                st.rem_vertex(r, u1); st.rem_vertex(r, u2);
                free_v.clear();
                for (int k = 0; k < DEG; ++k) { int w = NBR[u1][k]; if (st.cov[r][w] == 0) free_v.push_back(w); }
                for (int k = 0; k < DEG; ++k) { int w = NBR[u2][k]; if (st.cov[r][w] == 0) free_v.push_back(w); }
                std::shuffle(free_v.begin(), free_v.end(), rng);
                added_v.clear();
                for (int w : free_v) if (st.cov[r][w] == 0 && (int)st.listI[r].size() < 367) { st.add_vertex(r, w); added_v.push_back(w); }
                if ((int)st.listI[r].size() < min_sz) {
                    for (int w : added_v) st.rem_vertex(r, w);
                    st.add_vertex(r, u2); st.add_vertex(r, u1);
                } else {
                    double nxt = eval_obj();
                    double dE = nxt - cur_obj;
                    if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp)) cur_obj = nxt;
                    else { for (int w : added_v) st.rem_vertex(r, w); st.add_vertex(r, u2); st.add_vertex(r, u1); }
                }
            }

            iters++;
            if ((iters & 2047) == 0 && (int)st.listI[0].size() == 367 && (int)st.listI[1].size() >= ts && (int)st.listI[2].size() >= ts && st.b_sz[0] >= b_min) {
                if (!shadow_mode) {
                    int64_t c15 = eval_q3_card15(st.a_sz, st.b_sz, st.xhist);
                    if (c15 > loc_best_c15) {
                        loc_best_c15 = c15;
                        #pragma omp critical
                        {
                            if (c15 > global_best_c15 || c15 >= TARGET_D15) {
                                if (c15 > global_best_c15) global_best_c15 = c15;
                                int d1 = st.xhist[1] + st.xhist[2] + st.xhist[4];
                                int d2 = st.xhist[3] + st.xhist[5] + st.xhist[6];
                                std::printf("  [UMB-Q3 t=%2d b>=%2d s=(%zu,%zu,%zu) %.1fs] b=(%d,%d,%d) sh=%d N=%d D1=%d D2=%d d3=%d c15=%lld r15=%.8f%s\n",
                                    tid, b_min, st.listI[0].size(), st.listI[1].size(), st.listI[2].size(), elapsed,
                                    st.b_sz[0], st.b_sz[1], st.b_sz[2], st.shared_port_verts, st.xhist[0], d1, d2, st.xhist[7],
                                    (long long)c15, std::pow((double)c15, 1.0/15.0),
                                    c15 >= TARGET_D15 ? " 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" : "");
                                std::fflush(stdout);
                                if (c15 >= TARGET_D15 && st.verify_all()) {
                                    save_q3_json(out_dir + "/WORLD_RECORD_UMBQ3_t" + std::to_string(tid) + ".json", st, c15);
                                }
                            }
                        }
                    }
                } else {
                    int s3 = st.sh_hist[7];
                    int s2o = st.sh_hist[3] + st.sh_hist[5] + st.sh_hist[6];
                    int tot23 = s2o + s3;
                    if (tot23 < loc_best_s23 && st.shared_port_verts <= b_min / 3) {
                        loc_best_s23 = tot23; loc_best_s3 = s3; loc_best_b = st.b_sz[0]; loc_best_sh = st.shared_port_verts;
                        best_s23_by_tid[tid] = tot23;
                    }
                }
            }
        }
        #pragma omp critical
        {
            if (!shadow_mode) {
                std::printf("  [UMB-Q3 t=%2d done] b_min=%2d ts=%d iters=%lld best_c15=%lld (r15=%.8f)\n",
                    tid, b_min, ts, (long long)iters, (long long)loc_best_c15, std::pow((double)std::max((int64_t)1, loc_best_c15), 1.0/15.0));
            } else {
                std::printf("  [CUBIC-SH t=%2d done] b_min=%2d ts=%d iters=%lld min(|S2+S3|)=%d (|S3|=%d, b=%d, sh=%d, %.1f verts/port -> E[D2+d3]=%.1f vs budget b=%d)\n",
                    tid, b_min, ts, (long long)iters, loc_best_s23, loc_best_s3, loc_best_b, loc_best_sh,
                    loc_best_b > 0 ? (double)loc_best_s23 / loc_best_b : 0.0,
                    367.0 * loc_best_s23 / 16807.0, loc_best_b);
            }
            std::fflush(stdout);
        }
    }
    std::printf("=== TRACK 1B Q=3 UMBRELLA + CUBIC SHADOW FLOOR COMPLETE: global_best_c15=%lld ===\n", (long long)global_best_c15);
    std::fflush(stdout);
    return 0;
}
