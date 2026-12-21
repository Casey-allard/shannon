// solver2.cpp — High-speed cache-resident C++20 solver for C_7^{boxtimes 7}
// 1. Infeasible M_target (=3687, 3688, ...) min-conflict tabu/SA with c012 reservoir
// 2. Feasible plateau tabu + exact 1->2 & 2->3 ejection scanner
// 3. Pure from-scratch Bohr-biased constructive greedy + backfill + tabu (40-mode & 19-mode & random)
// CPU-only, pure C++20 stdlib + pthreads. Zero external deps.

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

static constexpr int D = 7;
static constexpr int Q = 7;
static constexpr int N = 823543; // 7^7
static constexpr double TWO_PI = 6.283185307179586476925286766559;

static int32_t P7[D];
static uint8_t DIG[N][D];
static int32_t STEP[D][Q][3];
static double COS_LUT[Q];
static double SIN_LUT[Q];

static void init_tables() {
    P7[0] = 1;
    for (int j = 1; j < D; ++j) P7[j] = P7[j - 1] * Q;
    for (int u = 0; u < N; ++u) {
        int x = u;
        for (int j = 0; j < D; ++j) {
            DIG[u][j] = static_cast<uint8_t>(x % Q);
            x /= Q;
        }
    }
    for (int j = 0; j < D; ++j) {
        for (int a = 0; a < Q; ++a) {
            STEP[j][a][0] = ((a + Q - 1) % Q) * P7[j];
            STEP[j][a][1] = a * P7[j];
            STEP[j][a][2] = ((a + 1) % Q) * P7[j];
        }
    }
    for (int r = 0; r < Q; ++r) {
        COS_LUT[r] = std::cos(TWO_PI * r / Q);
        SIN_LUT[r] = std::sin(TWO_PI * r / Q);
    }
}

static inline bool is_adj(int u, int v) {
    if (u == v) return false;
    const uint8_t* a = DIG[u];
    const uint8_t* b = DIG[v];
    for (int j = 0; j < D; ++j) {
        int df = static_cast<int>(a[j]) - static_cast<int>(b[j]);
        if (df < 0) df = -df;
        if (df > 1 && df < Q - 1) return false;
    }
    return true;
}

static inline bool verify_indset(const std::vector<int>& pts) {
    std::vector<uint8_t> seen(N, 0);
    for (int u : pts) {
        if (u < 0 || u >= N || seen[u]) return false;
        seen[u] = 1;
    }
    for (int u : pts) {
        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]];
        const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]];
        const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]];
        const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];
        for (int i6 = 0; i6 < 3; ++i6) {
            int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) {
                int v5 = v6 + s5[i5];
                for (int i4 = 0; i4 < 3; ++i4) {
                    int v4 = v5 + s4[i4];
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int v3 = v4 + s3[i3];
                        for (int i2 = 0; i2 < 3; ++i2) {
                            int v2 = v3 + s2[i2];
                            for (int i1 = 0; i1 < 3; ++i1) {
                                int v1 = v2 + s1[i1];
                                int w0 = v1 + s0[0];
                                int w1 = v1 + s0[1];
                                int w2 = v1 + s0[2];
                                if (w0 != u && seen[w0]) return false;
                                if (w1 != u && seen[w1]) return false;
                                if (w2 != u && seen[w2]) return false;
                            }
                        }
                    }
                }
            }
        }
    }
    return true;
}

static std::vector<int> load_witness(const std::string& path) {
    std::ifstream in(path);
    std::vector<int> pts;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int code = 0;
        bool ok = true;
        for (int j = 0; j < D; ++j) {
            int x;
            if (!(iss >> x)) { ok = false; break; }
            code += x * P7[j];
        }
        if (ok) pts.push_back(code);
    }
    return pts;
}

static void save_witness(const std::string& path, const std::vector<int>& pts, const std::string& header) {
    std::vector<int> sorted = pts;
    std::sort(sorted.begin(), sorted.end());
    std::ofstream out(path);
    out << "# " << header << "\n";
    for (int u : sorted) {
        const uint8_t* d = DIG[u];
        for (int j = 0; j < D; ++j) {
            if (j) out << ' ';
            out << static_cast<int>(d[j]);
        }
        out << '\n';
    }
}

static int intersect_size(const std::vector<int>& a, const std::vector<int>& b) {
    std::vector<int> sa = a, sb = b;
    std::sort(sa.begin(), sa.end());
    std::sort(sb.begin(), sb.end());
    int i = 0, j = 0, cnt = 0;
    while (i < static_cast<int>(sa.size()) && j < static_cast<int>(sb.size())) {
        if (sa[i] == sb[j]) { ++cnt; ++i; ++j; }
        else if (sa[i] < sb[j]) ++i;
        else ++j;
    }
    return cnt;
}

struct BohrSpec {
    std::vector<std::array<uint8_t, D>> chis;
    std::vector<double> weights;
    std::vector<double> phases;
};

static std::vector<float> eval_bohr(const BohrSpec& sp) {
    int R = static_cast<int>(sp.chis.size());
    std::vector<double> cph(R), sph(R);
    for (int r = 0; r < R; ++r) {
        cph[r] = sp.weights[r] * std::cos(sp.phases[r]);
        sph[r] = sp.weights[r] * std::sin(sp.phases[r]);
    }
    std::vector<float> out(N, 0.0f);
    for (int u = 0; u < N; ++u) {
        const uint8_t* d = DIG[u];
        double val = 0.0;
        for (int r = 0; r < R; ++r) {
            const auto& ch = sp.chis[r];
            int s = (d[0]*ch[0] + d[1]*ch[1] + d[2]*ch[2] + d[3]*ch[3] + d[4]*ch[4] + d[5]*ch[5] + d[6]*ch[6]) % Q;
            val += COS_LUT[s] * cph[r] + SIN_LUT[s] * sph[r];
        }
        out[u] = static_cast<float>(val);
    }
    return out;
}

// Fast empirical Bohr spec extractor: pick top-K modes from a curated rich character set
// (all 2-coord modes on (5,6) + all 4-coord/5-coord cyclic & sparse modes on 0..4!)
static BohrSpec fit_rich_bohr(const std::vector<int>& pts, int max_modes = 42) {
    std::vector<std::array<uint8_t, D>> cands;
    // All non-zero 2-coord modes on (5,6) (24 unique up to sign)
    for (int a = 1; a <= 3; ++a) {
        for (int b = 0; b < Q; ++b) {
            cands.push_back({0,0,0,0,0,static_cast<uint8_t>(a),static_cast<uint8_t>(b)});
        }
    }
    for (int b = 1; b <= 3; ++b) {
        cands.push_back({0,0,0,0,0,0,static_cast<uint8_t>(b)});
    }
    // Top known weight-4/5 patterns on (0..4) and all their cyclic shifts + multipliers
    const std::vector<std::array<uint8_t, 5>> bases5 = {
        {1,1,0,1,4}, {1,3,6,6,0}, {0,1,3,6,1}, {3,6,6,0,1}, {1,0,1,3,1},
        {0,2,6,5,3}, {1,2,3,0,5}, {2,3,0,2,1}, {3,0,2,6,2}, {2,6,5,4,0},
        {2,5,2,5,0}, {2,5,2,5,5}, {0,1,3,6,2}, {0,3,1,6,6}, {1,6,6,0,4},
        {3,1,6,6,0}, {1,1,0,3,1}, {1,0,3,1,6}, {3,5,5,0,1}, {2,2,0,6,3},
        {0,1,4,2,2}, {2,5,2,5,2}, {1,2,2,6,0}, {1,3,6,0,0},
    };
    for (const auto& b : bases5) {
        for (int r = 0; r < 5; ++r) {
            std::array<uint8_t, D> ch{};
            for (int j = 0; j < 5; ++j) ch[j] = b[(j + r) % 5];
            cands.push_back(ch);
        }
    }
    // Deduplicate canonically
    std::vector<std::pair<double, std::tuple<std::array<uint8_t, D>, double>>> scored;
    std::vector<std::array<uint8_t, D>> seen;
    double inv_m = 1.0 / std::max<size_t>(1, pts.size());
    for (auto ch : cands) {
        // canonicalize: first nonzero in {1,2,3}
        int fn = 0;
        while (fn < D && ch[fn] == 0) ++fn;
        if (fn == D) continue;
        if (ch[fn] > 3) {
            for (int j = 0; j < D; ++j) ch[j] = static_cast<uint8_t>((Q - ch[j]) % Q);
        }
        bool dup = false;
        for (const auto& s : seen) if (s == ch) { dup = true; break; }
        if (dup) continue;
        seen.push_back(ch);
        double re = 0.0, im = 0.0;
        for (int u : pts) {
            const uint8_t* d = DIG[u];
            int s = (d[0]*ch[0] + d[1]*ch[1] + d[2]*ch[2] + d[3]*ch[3] + d[4]*ch[4] + d[5]*ch[5] + d[6]*ch[6]) % Q;
            re += COS_LUT[s];
            im += SIN_LUT[s];
        }
        double mag = std::hypot(re, im) * inv_m;
        double ph = std::atan2(im, re);
        if (mag >= 0.20) scored.push_back({mag, {ch, ph}});
    }
    std::sort(scored.begin(), scored.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    BohrSpec sp;
    int take = std::min<int>(max_modes, static_cast<int>(scored.size()));
    for (int i = 0; i < take; ++i) {
        sp.chis.push_back(std::get<0>(scored[i].second));
        sp.weights.push_back(scored[i].first);
        sp.phases.push_back(std::get<1>(scored[i].second));
    }
    return sp;
}

// ============================================================================
// INFEASIBLE FIXED-SIZE MIN-CONFLICT TABU / SA (with c012 reservoir!)
// Drives total_edges -> 0 at FIXED size M_target = 3687 (or higher!)
// ============================================================================
struct InfeasState {
    static constexpr int MAX_RES_C = 2; // maintain exact list of non-set vertices with conf <= 2
    std::vector<uint8_t> in_set;
    std::vector<uint8_t> conf;
    std::vector<int32_t> sel;
    std::vector<int32_t> sel_pos;
    std::vector<int32_t> bad; // sel vertices with conf > 0
    std::vector<int32_t> bad_pos;
    std::vector<int32_t> res; // non-set vertices with conf <= MAX_RES_C
    std::vector<int32_t> res_pos;
    std::vector<int32_t> tabu_in;
    std::vector<int32_t> tabu_out;
    int64_t total_edges = 0;

    InfeasState()
        : in_set(N, 0), conf(N, 0), sel_pos(N, -1), bad_pos(N, -1), res_pos(N, -1),
          tabu_in(N, 0), tabu_out(N, 0) {
        sel.reserve(4500);
        bad.reserve(4500);
        res.reserve(300000);
    }

    inline void bad_add(int w) {
        if (bad_pos[w] >= 0) return;
        bad_pos[w] = static_cast<int32_t>(bad.size());
        bad.push_back(w);
    }
    inline void bad_del(int w) {
        int p = bad_pos[w];
        if (p < 0) return;
        int last = bad.back();
        bad[p] = last;
        bad_pos[last] = p;
        bad.pop_back();
        bad_pos[w] = -1;
    }
    inline void res_add(int w) {
        if (res_pos[w] >= 0) return;
        res_pos[w] = static_cast<int32_t>(res.size());
        res.push_back(w);
    }
    inline void res_del(int w) {
        int p = res_pos[w];
        if (p < 0) return;
        int last = res.back();
        res[p] = last;
        res_pos[last] = p;
        res.pop_back();
        res_pos[w] = -1;
    }

    void load_and_pad(const std::vector<int>& pts, int target_m, std::mt19937_64& rng) {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf.begin(), conf.end(), 0);
        std::fill(sel_pos.begin(), sel_pos.end(), -1);
        std::fill(bad_pos.begin(), bad_pos.end(), -1);
        std::fill(res_pos.begin(), res_pos.end(), -1);
        std::fill(tabu_in.begin(), tabu_in.end(), 0);
        std::fill(tabu_out.begin(), tabu_out.end(), 0);
        sel.clear();
        bad.clear();
        res.clear();
        total_edges = 0;
        for (int u : pts) add_v(u);
        // Build res list once cleanly
        res.clear();
        std::fill(res_pos.begin(), res_pos.end(), -1);
        for (int w = 0; w < N; ++w) {
            if (!in_set[w] && conf[w] <= MAX_RES_C) res_add(w);
        }
        // Pad up to target_m using lowest-conflict vertices from res
        while (static_cast<int>(sel.size()) < target_m) {
            int best_v = -1;
            int best_c = 999;
            if (!res.empty()) {
                for (int t = 0; t < 200; ++t) {
                    int v = res[rng() % res.size()];
                    if (conf[v] < best_c) { best_c = conf[v]; best_v = v; if (best_c <= 1) break; }
                }
            }
            if (best_v < 0) {
                best_v = static_cast<int>(rng() % N);
                while (in_set[best_v]) best_v = (best_v + 1) % N;
            }
            add_v_maint(best_v);
        }
    }

    // Fast add without res maintenance (used only during initial bulk load before rebuilding res)
    inline void add_v(int u) {
        in_set[u] = 1;
        sel_pos[u] = static_cast<int32_t>(sel.size());
        sel.push_back(u);
        total_edges += conf[u];
        if (conf[u] > 0) bad_add(u);

        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]];
        const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]];
        const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]];
        const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];
        for (int i6 = 0; i6 < 3; ++i6) {
            int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) {
                int v5 = v6 + s5[i5];
                for (int i4 = 0; i4 < 3; ++i4) {
                    int v4 = v5 + s4[i4];
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int v3 = v4 + s3[i3];
                        for (int i2 = 0; i2 < 3; ++i2) {
                            int v2 = v3 + s2[i2];
                            for (int i1 = 0; i1 < 3; ++i1) {
                                int v1 = v2 + s1[i1];
                                int w0 = v1 + s0[0];
                                int w1 = v1 + s0[1];
                                int w2 = v1 + s0[2];
                                if (++conf[w0] == 1 && in_set[w0] && w0 != u) bad_add(w0);
                                if (++conf[w1] == 1 && in_set[w1] && w1 != u) bad_add(w1);
                                if (++conf[w2] == 1 && in_set[w2] && w2 != u) bad_add(w2);
                            }
                        }
                    }
                }
            }
        }
        conf[u]--;
    }

    inline void add_v_maint(int u) {
        res_del(u);
        in_set[u] = 1;
        sel_pos[u] = static_cast<int32_t>(sel.size());
        sel.push_back(u);
        total_edges += conf[u];
        if (conf[u] > 0) bad_add(u);

        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]];
        const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]];
        const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]];
        const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];
        for (int i6 = 0; i6 < 3; ++i6) {
            int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) {
                int v5 = v6 + s5[i5];
                for (int i4 = 0; i4 < 3; ++i4) {
                    int v4 = v5 + s4[i4];
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int v3 = v4 + s3[i3];
                        for (int i2 = 0; i2 < 3; ++i2) {
                            int v2 = v3 + s2[i2];
                            for (int i1 = 0; i1 < 3; ++i1) {
                                int v1 = v2 + s1[i1];
                                int ws[3] = {v1 + s0[0], v1 + s0[1], v1 + s0[2]};
                                for (int k = 0; k < 3; ++k) {
                                    int w = ws[k];
                                    uint8_t c = ++conf[w];
                                    if (c == 1) {
                                        if (in_set[w] && w != u) bad_add(w);
                                    } else if (c == MAX_RES_C + 1) {
                                        res_del(w);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        conf[u]--;
    }

    inline void rem_v_maint(int u) {
        in_set[u] = 0;
        bad_del(u);
        int p = sel_pos[u];
        int last = sel.back();
        sel[p] = last;
        sel_pos[last] = p;
        sel.pop_back();
        sel_pos[u] = -1;
        total_edges -= conf[u];

        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]];
        const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]];
        const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]];
        const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];
        for (int i6 = 0; i6 < 3; ++i6) {
            int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) {
                int v5 = v6 + s5[i5];
                for (int i4 = 0; i4 < 3; ++i4) {
                    int v4 = v5 + s4[i4];
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int v3 = v4 + s3[i3];
                        for (int i2 = 0; i2 < 3; ++i2) {
                            int v2 = v3 + s2[i2];
                            for (int i1 = 0; i1 < 3; ++i1) {
                                int v1 = v2 + s1[i1];
                                int ws[3] = {v1 + s0[0], v1 + s0[1], v1 + s0[2]};
                                for (int k = 0; k < 3; ++k) {
                                    int w = ws[k];
                                    uint8_t c = --conf[w];
                                    if (c == 0) {
                                        if (in_set[w] && w != u) bad_del(w);
                                    } else if (c == MAX_RES_C) {
                                        if (!in_set[w] && w != u) res_add(w);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        conf[u]++;
        if (conf[u] <= MAX_RES_C) res_add(u);
    }

    // Run infeasible min-conflict tabu targeting total_edges == 0!
    // Returns true if zero-conflict independent set of size target_m is found.
    bool run_min_conflict_tabu(int max_iters, std::mt19937_64& rng, const std::vector<float>& bohr_w,
                               double bohr_alpha, int tenure_base, int64_t& min_edges_seen,
                               std::vector<int>& out_pts) {
        for (int it = 1; it <= max_iters; ++it) {
            if (total_edges == 0) {
                out_pts = sel;
                min_edges_seen = 0;
                return true;
            }
            if (total_edges < min_edges_seen) min_edges_seen = total_edges;
            if (bad.empty() || res.empty()) break;

            // Choose a bad vertex u (prefer non-tabu, or highest conf[u] among sample)
            int u = bad[rng() % bad.size()];
            int bsamp = std::min<int>(8, static_cast<int>(bad.size()));
            int best_cu = -1000;
            for (int t = 0; t < bsamp; ++t) {
                int cand = bad[rng() % bad.size()];
                int sc = static_cast<int>(conf[cand]) * 10 - (tabu_out[cand] > it ? 50 : 0);
                if (sc > best_cu) { best_cu = sc; u = cand; }
            }

            // Temporarily remove u so conf[v] reflects exact conflict delta of adding v!
            rem_v_maint(u);
            if (total_edges == 0 && !res.empty()) {
                // Check if ANY free vertex (conf == 0) exists right in res!
                int sample_f = std::min<int>(200, static_cast<int>(res.size()));
                for (int t = 0; t < sample_f; ++t) {
                    int v = res[rng() % res.size()];
                    if (conf[v] == 0) {
                        add_v_maint(v);
                        out_pts = sel;
                        min_edges_seen = 0;
                        return true;
                    }
                }
            }

            // Sample candidates from res (all have conf <= 2!) and pick best non-tabu
            size_t rl = res.size();
            int sample_k = std::min<int>(48, static_cast<int>(rl));
            int best_v = -1;
            double best_sc = 1e18;
            for (int t = 0; t < sample_k; ++t) {
                int v = res[rng() % rl];
                if (v == u) continue;
                int cv = conf[v];
                double sc = static_cast<double>(cv);
                if (tabu_in[v] > it && (total_edges + cv > 0)) sc += 50.0;
                if (bohr_alpha > 0.0) sc -= bohr_alpha * bohr_w[v];
                double r = static_cast<double>(rng() & 0xFFFF) / 65536.0;
                sc += 0.25 * r;
                if (sc < best_sc) {
                    best_sc = sc;
                    best_v = v;
                    if (cv == 0 && tabu_in[v] <= it && bohr_alpha == 0.0) break;
                }
            }
            if (best_v < 0) best_v = u;
            add_v_maint(best_v);

            int ten = tenure_base + static_cast<int>(rng() % (tenure_base / 2 + 7));
            tabu_in[u] = it + ten;
            tabu_out[best_v] = it + (ten / 2 + 1);

            if (total_edges == 0) {
                out_pts = sel;
                min_edges_seen = 0;
                return true;
            }
            if (total_edges < min_edges_seen) min_edges_seen = total_edges;

            // If drifting far into infeasible territory (edges > 14), softly reset? No, keep mild restart threshold
            if (total_edges > 22 && (it % 2000 == 0)) break;
        }
        return false;
    }
};

// ============================================================================
// FEASIBLE STATE: Exact 1->2 & 2->3 Ejection Scanner + Bohr-biased Greedy+Tabu
// ============================================================================
struct FeasState {
    std::vector<uint8_t> in_set;
    std::vector<uint8_t> conf;
    std::vector<uint32_t> sum_nb;
    std::vector<int32_t> sel;
    std::vector<int32_t> sel_pos;
    std::vector<int32_t> free_list;
    std::vector<int32_t> free_pos;
    std::vector<int32_t> c1_list;
    std::vector<int32_t> c1_pos;
    std::vector<int32_t> tabu_until;

    FeasState()
        : in_set(N, 0), conf(N, 0), sum_nb(N, 0),
          sel_pos(N, -1), free_pos(N, -1), c1_pos(N, -1), tabu_until(N, 0) {
        sel.reserve(5000);
        free_list.reserve(N);
        c1_list.reserve(200000);
        reset();
    }

    void reset() {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf.begin(), conf.end(), 0);
        std::fill(sum_nb.begin(), sum_nb.end(), 0);
        std::fill(sel_pos.begin(), sel_pos.end(), -1);
        std::fill(c1_pos.begin(), c1_pos.end(), -1);
        std::fill(tabu_until.begin(), tabu_until.end(), 0);
        sel.clear();
        c1_list.clear();
        free_list.resize(N);
        for (int i = 0; i < N; ++i) { free_list[i] = i; free_pos[i] = i; }
    }

    inline void free_add(int w) {
        if (free_pos[w] >= 0) return;
        free_pos[w] = static_cast<int32_t>(free_list.size());
        free_list.push_back(w);
    }
    inline void free_del(int w) {
        int p = free_pos[w];
        if (p < 0) return;
        int last = free_list.back();
        free_list[p] = last;
        free_pos[last] = p;
        free_list.pop_back();
        free_pos[w] = -1;
    }
    inline void c1_add(int w) {
        if (c1_pos[w] >= 0) return;
        c1_pos[w] = static_cast<int32_t>(c1_list.size());
        c1_list.push_back(w);
    }
    inline void c1_del(int w) {
        int p = c1_pos[w];
        if (p < 0) return;
        int last = c1_list.back();
        c1_list[p] = last;
        c1_pos[last] = p;
        c1_list.pop_back();
        c1_pos[w] = -1;
    }

    inline void add_v(int u) {
        free_del(u);
        c1_del(u);
        in_set[u] = 1;
        sel_pos[u] = static_cast<int32_t>(sel.size());
        sel.push_back(u);
        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]];
        const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]];
        const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]];
        const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];
        for (int i6 = 0; i6 < 3; ++i6) {
            int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) {
                int v5 = v6 + s5[i5];
                for (int i4 = 0; i4 < 3; ++i4) {
                    int v4 = v5 + s4[i4];
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int v3 = v4 + s3[i3];
                        for (int i2 = 0; i2 < 3; ++i2) {
                            int v2 = v3 + s2[i2];
                            for (int i1 = 0; i1 < 3; ++i1) {
                                int v1 = v2 + s1[i1];
                                int ws[3] = {v1 + s0[0], v1 + s0[1], v1 + s0[2]};
                                for (int k = 0; k < 3; ++k) {
                                    int w = ws[k];
                                    uint8_t c = ++conf[w];
                                    sum_nb[w] += static_cast<uint32_t>(u);
                                    if (c == 1) { if (!in_set[w]) { free_del(w); c1_add(w); } }
                                    else if (c == 2) { c1_del(w); }
                                }
                            }
                        }
                    }
                }
            }
        }
        conf[u]--;
        sum_nb[u] -= static_cast<uint32_t>(u);
    }

    inline void rem_v(int u) {
        in_set[u] = 0;
        int p = sel_pos[u];
        int last = sel.back();
        sel[p] = last;
        sel_pos[last] = p;
        sel.pop_back();
        sel_pos[u] = -1;
        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]];
        const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]];
        const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]];
        const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];
        for (int i6 = 0; i6 < 3; ++i6) {
            int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) {
                int v5 = v6 + s5[i5];
                for (int i4 = 0; i4 < 3; ++i4) {
                    int v4 = v5 + s4[i4];
                    for (int i3 = 0; i3 < 3; ++i3) {
                        int v3 = v4 + s3[i3];
                        for (int i2 = 0; i2 < 3; ++i2) {
                            int v2 = v3 + s2[i2];
                            for (int i1 = 0; i1 < 3; ++i1) {
                                int v1 = v2 + s1[i1];
                                int ws[3] = {v1 + s0[0], v1 + s0[1], v1 + s0[2]};
                                for (int k = 0; k < 3; ++k) {
                                    int w = ws[k];
                                    uint8_t c = --conf[w];
                                    sum_nb[w] -= static_cast<uint32_t>(u);
                                    if (c == 0) { if (!in_set[w] && w != u) { c1_del(w); free_add(w); } }
                                    else if (c == 1) { if (!in_set[w] && w != u) { c1_add(w); } }
                                }
                            }
                        }
                    }
                }
            }
        }
        conf[u]++;
        sum_nb[u] += static_cast<uint32_t>(u);
        free_add(u);
    }

    void load_set(const std::vector<int>& pts) {
        reset();
        for (int u : pts) add_v(u);
    }

    // Pure Bohr-biased greedy construction from scratch
    void build_bohr_greedy(const std::vector<float>& bohr_w, std::mt19937_64& rng, double noise) {
        reset();
        float mn = 1e30f, mx = -1e30f;
        for (int u = 0; u < N; ++u) {
            if (bohr_w[u] < mn) mn = bohr_w[u];
            if (bohr_w[u] > mx) mx = bohr_w[u];
        }
        float range = std::max(1e-6f, mx - mn);
        constexpr int BINS = 512;
        std::vector<std::vector<int>> buckets(BINS);
        for (int b = 0; b < BINS; ++b) buckets[b].reserve(N / BINS + 64);
        double inv_r = (BINS - 1) / (range + noise + 1e-9);
        for (int u = 0; u < N; ++u) {
            double r = static_cast<double>(rng() & 0xFFFF) / 65536.0;
            int bi = static_cast<int>(((bohr_w[u] - mn) + noise * r) * inv_r);
            if (bi < 0) bi = 0;
            if (bi >= BINS) bi = BINS - 1;
            buckets[bi].push_back(u);
        }
        for (int b = BINS - 1; b >= 0; --b) {
            auto& bk = buckets[b];
            for (size_t i = bk.size(); i > 1; --i) std::swap(bk[i - 1], bk[rng() % i]);
            for (int u : bk) {
                if (conf[u] == 0 && !in_set[u]) add_v(u);
            }
        }
        while (!free_list.empty()) add_v(free_list.back());
    }

    int try_all_1to2() {
        int gains = 0;
        std::vector<int> snap = sel;
        std::vector<int> cands;
        cands.reserve(128);
        for (int s : snap) {
            if (!in_set[s]) continue;
            cands.clear();
            const uint8_t* d = DIG[s];
            const int32_t* s0 = STEP[0][d[0]];
            const int32_t* s1 = STEP[1][d[1]];
            const int32_t* s2 = STEP[2][d[2]];
            const int32_t* s3 = STEP[3][d[3]];
            const int32_t* s4 = STEP[4][d[4]];
            const int32_t* s5 = STEP[5][d[5]];
            const int32_t* s6 = STEP[6][d[6]];
            for (int i6 = 0; i6 < 3; ++i6) { int v6 = s6[i6];
            for (int i5 = 0; i5 < 3; ++i5) { int v5 = v6 + s5[i5];
            for (int i4 = 0; i4 < 3; ++i4) { int v4 = v5 + s4[i4];
            for (int i3 = 0; i3 < 3; ++i3) { int v3 = v4 + s3[i3];
            for (int i2 = 0; i2 < 3; ++i2) { int v2 = v3 + s2[i2];
            for (int i1 = 0; i1 < 3; ++i1) { int v1 = v2 + s1[i1];
                int w0 = v1 + s0[0], w1 = v1 + s0[1], w2 = v1 + s0[2];
                if (conf[w0] == 1 && !in_set[w0]) cands.push_back(w0);
                if (conf[w1] == 1 && !in_set[w1]) cands.push_back(w1);
                if (conf[w2] == 1 && !in_set[w2]) cands.push_back(w2);
            }}}}}}
            int k = static_cast<int>(cands.size());
            if (k < 2) continue;
            int ba = -1, bb = -1;
            for (int i = 0; i < k && ba < 0; ++i) {
                for (int j = i + 1; j < k; ++j) {
                    if (!is_adj(cands[i], cands[j])) { ba = cands[i]; bb = cands[j]; break; }
                }
            }
            if (ba >= 0) {
                rem_v(s);
                add_v(ba);
                add_v(bb);
                while (!free_list.empty()) add_v(free_list.back());
                ++gains;
            }
        }
        return gains;
    }

    // Check if free_list contains an independent set of size 3 (exact O(k^3) with early exit)
    bool find_ind3_in_free(int& a, int& b, int& c) const {
        int k = static_cast<int>(free_list.size());
        if (k < 3) return false;
        if (k > 64) k = 64;
        for (int i = 0; i < k - 2; ++i) {
            int ui = free_list[i];
            for (int j = i + 1; j < k - 1; ++j) {
                int uj = free_list[j];
                if (is_adj(ui, uj)) continue;
                for (int l = j + 1; l < k; ++l) {
                    int ul = free_list[l];
                    if (!is_adj(ui, ul) && !is_adj(uj, ul)) {
                        a = ui; b = uj; c = ul;
                        return true;
                    }
                }
            }
        }
        return false;
    }

    // Scan close pairs (d_inf <= 2) for exact 2->3 ejection!
    int try_random_2to3(int checks, std::mt19937_64& rng) {
        int gains = 0;
        // Precompute close pairs (d_inf <= 2)
        int m = static_cast<int>(sel.size());
        for (int t = 0; t < checks; ++t) {
            int s1 = sel[rng() % m];
            // Pick s2 from close selected vertices by sampling or scanning 25 random
            int s2 = -1;
            for (int q = 0; q < 200; ++q) {
                int cand = sel[rng() % m];
                if (cand == s1) continue;
                const uint8_t* a = DIG[s1];
                const uint8_t* b = DIG[cand];
                bool close = true;
                for (int j = 0; j < D; ++j) {
                    int df = static_cast<int>(a[j]) - static_cast<int>(b[j]);
                    if (df < 0) df = -df;
                    if (df > Q / 2) df = Q - df;
                    if (df > 2) { close = false; break; }
                }
                if (close) { s2 = cand; break; }
            }
            if (s2 < 0) continue;
            rem_v(s1);
            rem_v(s2);
            int a, b, c;
            if (find_ind3_in_free(a, b, c)) {
                add_v(a);
                add_v(b);
                add_v(c);
                while (!free_list.empty()) add_v(free_list.back());
                ++gains;
                m = static_cast<int>(sel.size());
            } else {
                add_v(s1);
                add_v(s2);
            }
        }
        return gains;
    }

    int tabu_plateau(int iters, std::mt19937_64& rng, const std::vector<float>& bohr_w,
                     double bohr_alpha, int tenure_base, int sample_k,
                     std::vector<int>& best_out, int& best_sz) {
        std::fill(tabu_until.begin(), tabu_until.end(), 0);
        for (int it = 1; it <= iters; ++it) {
            if (!free_list.empty()) {
                while (!free_list.empty()) add_v(free_list[rng() % free_list.size()]);
                if (static_cast<int>(sel.size()) > best_sz) {
                    best_sz = static_cast<int>(sel.size());
                    best_out = sel;
                }
                continue;
            }
            size_t cl = c1_list.size();
            if (cl == 0) break;
            int best_u = -1, best_s = -1;
            double best_sc = -1e18;
            int k = std::min<int>(sample_k, static_cast<int>(cl));
            for (int t = 0; t < k; ++t) {
                int u = c1_list[rng() % cl];
                int s = static_cast<int>(sum_nb[u]);
                if (s < 0 || s >= N || !in_set[s]) continue;
                double sc = (bohr_alpha > 0.0 ? bohr_alpha * (bohr_w[u] - bohr_w[s]) : 0.0)
                          + 0.35 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
                if (tabu_until[u] > it || tabu_until[s] > it) sc -= 100.0;
                if (sc > best_sc) { best_sc = sc; best_u = u; best_s = s; }
            }
            if (best_u < 0) continue;
            rem_v(best_s);
            if (conf[best_u] == 0 && !in_set[best_u]) add_v(best_u);
            tabu_until[best_s] = it + tenure_base + static_cast<int>(rng() % (tenure_base / 2 + 5));
            if (!free_list.empty()) {
                while (!free_list.empty()) add_v(free_list[rng() % free_list.size()]);
                if (static_cast<int>(sel.size()) > best_sz) {
                    best_sz = static_cast<int>(sel.size());
                    best_out = sel;
                }
            }
        }
        return best_sz;
    }
};

int main(int argc, char** argv) {
    init_tables();
    std::string seed_dir = (argc > 1) ? argv[1] : ".";
    std::string s3686_path = (argc > 2) ? argv[2] : "";
    int run_secs = (argc > 3) ? std::stoi(argv[3]) : 90;
    int n_threads = (argc > 4) ? std::stoi(argv[4]) : 8;

    auto s3686 = load_witness(s3686_path);
    std::vector<std::vector<int>> seeds;
    seeds.push_back(s3686);
    // Load any diverse M=3686 witnesses from Run 1!
    for (const std::string& fn : {
        "witness_p2_t4_r6_M3686.txt",
        "witness_p2_t5_r9_M3686.txt",
        "witness_p2_t5_r3_M3686.txt",
        "witness_p2_t1_r12_M3686.txt",
    }) {
        auto v = load_witness(seed_dir + "/" + fn);
        if (v.size() == 3686 && verify_indset(v)) seeds.push_back(v);
    }
    std::cout << "Loaded " << seeds.size() << " verified M=3686 basins for solver2!\n" << std::flush;

    // Extract rich 40-mode empirical Bohr potential from s3686 (ZERO coords!)
    BohrSpec rich40 = fit_rich_bohr(s3686, 40);
    std::vector<float> bohr40 = eval_bohr(rich40);
    std::cout << "Extracted rich Bohr potential: " << rich40.chis.size() << " modes.\n" << std::flush;

    std::mutex io_mtx;
    std::atomic<int> best_record{3686};
    std::atomic<int> best_pure40{0};
    std::atomic<int64_t> min_edges_3687{999};
    std::atomic<int64_t> infeas_runs{0};
    std::atomic<int64_t> eject_runs{0};
    std::atomic<int64_t> pure40_runs{0};
    std::vector<int> best_pts = s3686;

    auto t_end = std::chrono::steady_clock::now() + std::chrono::seconds(run_secs);
    std::vector<std::thread> threads;

    for (int tid = 0; tid < n_threads; ++tid) {
        threads.emplace_back([&, tid]() {
            std::mt19937_64 rng(0x20263687ULL + 999983ULL * (tid + 1));
            if (tid < 4) {
                // THREADS 0..3: INFEASIBLE M_target (= best_record + 1) MIN-CONFLICT TABU!
                InfeasState ist;
                std::vector<int> found_pts;
                while (std::chrono::steady_clock::now() < t_end) {
                    int tgt = best_record.load() + 1;
                    std::vector<int> base;
                    {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        if (best_pts.size() >= static_cast<size_t>(tgt - 1) && (rng() % 2 == 0)) base = best_pts;
                        else base = seeds[rng() % seeds.size()];
                    }
                    ist.load_and_pad(base, tgt, rng);
                    int64_t me = 999;
                    double ba = (tid == 0) ? 0.0 : (tid == 1 ? 0.02 : (tid == 2 ? 0.05 : 0.0));
                    int ten = 12 + static_cast<int>(rng() % 30);
                    bool ok = ist.run_min_conflict_tabu(120000, rng, bohr40, ba, ten, me, found_pts);
                    int64_t rnum = ++infeas_runs;
                    int64_t prev_me = min_edges_3687.load();
                    if (me < prev_me && tgt == 3687) {
                        min_edges_3687.store(me);
                        std::lock_guard<std::mutex> lk(io_mtx);
                        std::cout << "[INFEAS tid=" << tid << " r=" << rnum << "] M=3687 min_edges=" << me << "\n" << std::flush;
                    }
                    if (ok && verify_indset(found_pts)) {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        int sz = static_cast<int>(found_pts.size());
                        if (sz > best_record.load()) {
                            best_record.store(sz);
                            best_pts = found_pts;
                            int i3686 = intersect_size(found_pts, s3686);
                            std::cout << "\n*** [INFEAS tid=" << tid << "] BREAKTHROUGH NEW RECORD M=" << sz
                                      << " (isect_3686=" << i3686 << ") ***\n\n" << std::flush;
                            save_witness(seed_dir + "/witness_RECORD_M" + std::to_string(sz) + ".txt",
                                         found_pts, "NEW RECORD M=" + std::to_string(sz) + " via infeasible min-conflict tabu");
                        }
                    }
                }
            } else if (tid < 6) {
                // THREADS 4..5: FEASIBLE PLATEAU WALK + EXACT 2->3 EJECTION SCANNER!
                FeasState fst;
                while (std::chrono::steady_clock::now() < t_end) {
                    std::vector<int> base;
                    {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        base = (rng() % 2 == 0) ? best_pts : seeds[rng() % seeds.size()];
                    }
                    fst.load_set(base);
                    int g1 = fst.try_all_1to2();
                    int g2 = fst.try_random_2to3(1500, rng);
                    int bsz = static_cast<int>(fst.sel.size());
                    std::vector<int> bpts = fst.sel;
                    fst.tabu_plateau(60000, rng, bohr40, (tid == 4 ? 0.0 : 0.08), 25, 32, bpts, bsz);
                    fst.load_set(bpts);
                    g1 += fst.try_all_1to2();
                    g2 += fst.try_random_2to3(1500, rng);
                    if (static_cast<int>(fst.sel.size()) > bsz) {
                        bsz = static_cast<int>(fst.sel.size());
                        bpts = fst.sel;
                    }
                    int64_t rnum = ++eject_runs;
                    if (bsz > best_record.load() && verify_indset(bpts)) {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        if (bsz > best_record.load()) {
                            best_record.store(bsz);
                            best_pts = bpts;
                            int i3686 = intersect_size(bpts, s3686);
                            std::cout << "\n*** [EJECT tid=" << tid << " r=" << rnum << "] NEW RECORD M=" << bsz
                                      << " (isect_3686=" << i3686 << ") ***\n\n" << std::flush;
                            save_witness(seed_dir + "/witness_RECORD_M" + std::to_string(bsz) + ".txt",
                                         bpts, "NEW RECORD M=" + std::to_string(bsz) + " via 2->3 ejection+tabu");
                        }
                    } else if (bsz == 3686 && (rnum % 2 == 0)) {
                        int i3686 = intersect_size(bpts, s3686);
                        if (i3686 <= 3150 && verify_indset(bpts)) {
                            std::lock_guard<std::mutex> lk(io_mtx);
                            std::string fn = seed_dir + "/witness_s2_far_M3686_i" + std::to_string(i3686) + ".txt";
                            save_witness(fn, bpts, "Far M=3686 isect_3686=" + std::to_string(i3686));
                            seeds.push_back(bpts);
                            std::cout << "[EJECT FAR] saved M=3686 isect_3686=" << i3686 << " (total basins=" << seeds.size() << ")\n" << std::flush;
                        }
                    }
                }
            } else {
                // THREADS 6..7: PURE FROM-SCRATCH 40-MODE BOHR-BIASED CONSTRUCTIVE GREEDY + BACKFILL + TABU!
                FeasState fst;
                while (std::chrono::steady_clock::now() < t_end) {
                    // Perturb phases slightly for multi-start diversity (ZERO coordinates seeded!)
                    BohrSpec sp = rich40;
                    double pjit = (tid == 6) ? 0.12 : 0.35;
                    for (auto& ph : sp.phases) ph += pjit * (static_cast<double>(rng() & 0xFFFF) / 65536.0 - 0.5);
                    auto bw = eval_bohr(sp);
                    double noise = 0.5 + 3.0 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
                    fst.build_bohr_greedy(bw, rng, noise);
                    int gsz = static_cast<int>(fst.sel.size());
                    fst.try_all_1to2();
                    int bsz = static_cast<int>(fst.sel.size());
                    std::vector<int> bpts = fst.sel;
                    fst.tabu_plateau(80000, rng, bw, 0.35, 25, 32, bpts, bsz);
                    fst.load_set(bpts);
                    fst.try_all_1to2();
                    fst.try_random_2to3(1000, rng);
                    if (static_cast<int>(fst.sel.size()) > bsz) {
                        bsz = static_cast<int>(fst.sel.size());
                        bpts = fst.sel;
                    }
                    int64_t rnum = ++pure40_runs;
                    if (bsz > best_pure40.load() && verify_indset(bpts)) {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        if (bsz > best_pure40.load()) {
                            best_pure40.store(bsz);
                            int i3686 = intersect_size(bpts, s3686);
                            std::cout << "[PURE40 tid=" << tid << " r=" << rnum << "] NEW SCRATCH BEST M=" << bsz
                                      << " (greedy=" << gsz << " noise=" << noise << " isect_3686=" << i3686 << ")\n" << std::flush;
                            save_witness(seed_dir + "/witness_pure40_BEST_M" + std::to_string(bsz) + ".txt",
                                         bpts, "Pure 40-mode Bohr-biased greedy+tabu M=" + std::to_string(bsz) + " greedy=" + std::to_string(gsz));
                        }
                    }
                    if (bsz > best_record.load() && verify_indset(bpts)) {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        if (bsz > best_record.load()) {
                            best_record.store(bsz);
                            best_pts = bpts;
                            std::cout << "\n*** [PURE40 BREAKTHROUGH] NEW RECORD M=" << bsz << " ***\n\n" << std::flush;
                            save_witness(seed_dir + "/witness_RECORD_M" + std::to_string(bsz) + ".txt",
                                         bpts, "NEW RECORD M=" + std::to_string(bsz) + " pure 40-mode Bohr!");
                        }
                    }
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    std::cout << "\n=== SOLVER2 DONE ===\n"
              << "best_record=" << best_record.load()
              << " | M=3687 min_edges=" << min_edges_3687.load()
              << " | infeas_runs=" << infeas_runs.load()
              << " | eject_runs=" << eject_runs.load()
              << " | pure40_runs=" << pure40_runs.load()
              << " | best_pure40=" << best_pure40.load() << "\n" << std::flush;
    return 0;
}
