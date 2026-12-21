// solver3.cpp — Final high-powered C++20 engine for C_7^{boxtimes 7}
// Track A (4 threads): Pure from-scratch K-mode Bohr-biased constructive greedy + backfill + tabu + 1->2/2->3
// Track B (4 threads): Infeasible M=3687 min-conflict tabu with EXACT c0 list + c1 list + adaptive ceiling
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
#include <vector>

static constexpr int D = 7;
static constexpr int Q = 7;
static constexpr int N = 823543;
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
        for (int i6 = 0; i6 < 3; ++i6) { int v6 = s6[i6];
        for (int i5 = 0; i5 < 3; ++i5) { int v5 = v6 + s5[i5];
        for (int i4 = 0; i4 < 3; ++i4) { int v4 = v5 + s4[i4];
        for (int i3 = 0; i3 < 3; ++i3) { int v3 = v4 + s3[i3];
        for (int i2 = 0; i2 < 3; ++i2) { int v2 = v3 + s2[i2];
        for (int i1 = 0; i1 < 3; ++i1) { int v1 = v2 + s1[i1];
            int w0 = v1 + s0[0], w1 = v1 + s0[1], w2 = v1 + s0[2];
            if (w0 != u && seen[w0]) return false;
            if (w1 != u && seen[w1]) return false;
            if (w2 != u && seen[w2]) return false;
        }}}}}}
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
        for (int j = 0; j < D; ++j) { if (j) out << ' '; out << static_cast<int>(d[j]); }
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

struct BohrMode {
    std::array<uint8_t, D> chi;
    double weight;
    double phase;
};

static std::vector<BohrMode> load_modes(const std::string& path) {
    std::ifstream in(path);
    std::vector<BohrMode> out;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        BohrMode m{};
        bool ok = true;
        for (int j = 0; j < D; ++j) {
            int c;
            if (!(iss >> c)) { ok = false; break; }
            m.chi[j] = static_cast<uint8_t>(c);
        }
        if (ok && (iss >> m.weight >> m.phase)) out.push_back(m);
    }
    return out;
}

static std::vector<float> eval_modes(const std::vector<BohrMode>& modes, double phase_jit, std::mt19937_64& rng) {
    int R = static_cast<int>(modes.size());
    std::vector<double> cph(R), sph(R);
    for (int r = 0; r < R; ++r) {
        double ph = modes[r].phase;
        if (phase_jit > 0.0) {
            ph += phase_jit * (static_cast<double>(rng() & 0xFFFF) / 65536.0 - 0.5);
        }
        cph[r] = modes[r].weight * std::cos(ph);
        sph[r] = modes[r].weight * std::sin(ph);
    }
    std::vector<float> out(N, 0.0f);
    for (int u = 0; u < N; ++u) {
        const uint8_t* d = DIG[u];
        double val = 0.0;
        for (int r = 0; r < R; ++r) {
            const auto& ch = modes[r].chi;
            int s = (d[0]*ch[0] + d[1]*ch[1] + d[2]*ch[2] + d[3]*ch[3] + d[4]*ch[4] + d[5]*ch[5] + d[6]*ch[6]) % Q;
            val += COS_LUT[s] * cph[r] + SIN_LUT[s] * sph[r];
        }
        out[u] = static_cast<float>(val);
    }
    return out;
}

// Infeasible fixed-size state with EXACT c0 list (conf==0) and c1 list (conf==1)!
// Guarantees NEVER missing a zero-conflict completion!
struct ExactInfeasState {
    std::vector<uint8_t> in_set;
    std::vector<uint8_t> conf;
    std::vector<int32_t> sel, sel_pos;
    std::vector<int32_t> bad, bad_pos;
    std::vector<int32_t> c0, c0_pos;
    std::vector<int32_t> c1, c1_pos;
    std::vector<int32_t> c2, c2_pos;
    std::vector<int32_t> tabu_in, tabu_out;
    int64_t total_edges = 0;

    ExactInfeasState()
        : in_set(N, 0), conf(N, 0), sel_pos(N, -1), bad_pos(N, -1),
          c0_pos(N, -1), c1_pos(N, -1), c2_pos(N, -1),
          tabu_in(N, 0), tabu_out(N, 0) {
        sel.reserve(4500);
        bad.reserve(4500);
        c0.reserve(50000);
        c1.reserve(150000);
        c2.reserve(250000);
    }

    static inline void vec_add(int w, std::vector<int32_t>& v, std::vector<int32_t>& pos) {
        if (pos[w] >= 0) return;
        pos[w] = static_cast<int32_t>(v.size());
        v.push_back(w);
    }
    static inline void vec_del(int w, std::vector<int32_t>& v, std::vector<int32_t>& pos) {
        int p = pos[w];
        if (p < 0) return;
        int last = v.back();
        v[p] = last;
        pos[last] = p;
        v.pop_back();
        pos[w] = -1;
    }

    inline void sync_nonset(int w, uint8_t c) {
        if (c == 0) { vec_del(w, c1, c1_pos); vec_del(w, c2, c2_pos); vec_add(w, c0, c0_pos); }
        else if (c == 1) { vec_del(w, c0, c0_pos); vec_del(w, c2, c2_pos); vec_add(w, c1, c1_pos); }
        else if (c == 2) { vec_del(w, c0, c0_pos); vec_del(w, c1, c1_pos); vec_add(w, c2, c2_pos); }
        else { vec_del(w, c0, c0_pos); vec_del(w, c1, c1_pos); vec_del(w, c2, c2_pos); }
    }

    inline void add_v_maint(int u) {
        vec_del(u, c0, c0_pos);
        vec_del(u, c1, c1_pos);
        vec_del(u, c2, c2_pos);
        in_set[u] = 1;
        sel_pos[u] = static_cast<int32_t>(sel.size());
        sel.push_back(u);
        total_edges += conf[u];
        if (conf[u] > 0) vec_add(u, bad, bad_pos);

        const uint8_t* d = DIG[u];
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
            int ws[3] = {v1 + s0[0], v1 + s0[1], v1 + s0[2]};
            for (int k = 0; k < 3; ++k) {
                int w = ws[k];
                uint8_t c = ++conf[w];
                if (in_set[w]) {
                    if (c == 1 && w != u) vec_add(w, bad, bad_pos);
                } else if (c <= 3) {
                    if (c == 1) { vec_del(w, c0, c0_pos); vec_add(w, c1, c1_pos); }
                    else if (c == 2) { vec_del(w, c1, c1_pos); vec_add(w, c2, c2_pos); }
                    else { vec_del(w, c2, c2_pos); }
                }
            }
        }}}}}}
        conf[u]--;
    }

    inline void rem_v_maint(int u) {
        in_set[u] = 0;
        vec_del(u, bad, bad_pos);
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
        for (int i6 = 0; i6 < 3; ++i6) { int v6 = s6[i6];
        for (int i5 = 0; i5 < 3; ++i5) { int v5 = v6 + s5[i5];
        for (int i4 = 0; i4 < 3; ++i4) { int v4 = v5 + s4[i4];
        for (int i3 = 0; i3 < 3; ++i3) { int v3 = v4 + s3[i3];
        for (int i2 = 0; i2 < 3; ++i2) { int v2 = v3 + s2[i2];
        for (int i1 = 0; i1 < 3; ++i1) { int v1 = v2 + s1[i1];
            int ws[3] = {v1 + s0[0], v1 + s0[1], v1 + s0[2]};
            for (int k = 0; k < 3; ++k) {
                int w = ws[k];
                uint8_t c = --conf[w];
                if (in_set[w]) {
                    if (c == 0 && w != u) vec_del(w, bad, bad_pos);
                } else if (c <= 2 && w != u) {
                    if (c == 0) { vec_del(w, c1, c1_pos); vec_add(w, c0, c0_pos); }
                    else if (c == 1) { vec_del(w, c2, c2_pos); vec_add(w, c1, c1_pos); }
                    else { vec_add(w, c2, c2_pos); }
                }
            }
        }}}}}}
        conf[u]++;
        sync_nonset(u, conf[u]);
    }

    void load_and_pad(const std::vector<int>& pts, int target_m, std::mt19937_64& rng) {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf.begin(), conf.end(), 0);
        std::fill(sel_pos.begin(), sel_pos.end(), -1);
        std::fill(bad_pos.begin(), bad_pos.end(), -1);
        std::fill(c0_pos.begin(), c0_pos.end(), -1);
        std::fill(c1_pos.begin(), c1_pos.end(), -1);
        std::fill(c2_pos.begin(), c2_pos.end(), -1);
        std::fill(tabu_in.begin(), tabu_in.end(), 0);
        std::fill(tabu_out.begin(), tabu_out.end(), 0);
        sel.clear(); bad.clear(); c0.clear(); c1.clear(); c2.clear();
        total_edges = 0;
        for (int u : pts) {
            in_set[u] = 1;
            sel_pos[u] = static_cast<int32_t>(sel.size());
            sel.push_back(u);
            total_edges += conf[u];
            if (conf[u] > 0) vec_add(u, bad, bad_pos);
            const uint8_t* d = DIG[u];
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
                if (++conf[w0] == 1 && in_set[w0] && w0 != u) vec_add(w0, bad, bad_pos);
                if (++conf[w1] == 1 && in_set[w1] && w1 != u) vec_add(w1, bad, bad_pos);
                if (++conf[w2] == 1 && in_set[w2] && w2 != u) vec_add(w2, bad, bad_pos);
            }}}}}}
            conf[u]--;
        }
        for (int w = 0; w < N; ++w) {
            if (!in_set[w] && conf[w] <= 2) sync_nonset(w, conf[w]);
        }
        // Pad to target_m using c0 first, then c1, then c2
        while (static_cast<int>(sel.size()) < target_m) {
            if (!c0.empty()) add_v_maint(c0[rng() % c0.size()]);
            else if (!c1.empty()) add_v_maint(c1[rng() % c1.size()]);
            else if (!c2.empty()) add_v_maint(c2[rng() % c2.size()]);
            else break;
        }
    }

    // Run exact c0/c1-guided min-conflict tabu targeting total_edges == 0!
    // Uses mild penalty weights on conflict edges to smoothly tunnel through 1..6-edge barriers.
    bool run_tabu(int max_iters, std::mt19937_64& rng, const std::vector<float>& bohr_w,
                  double bohr_alpha, int tenure_base, int64_t& min_edges_seen,
                  std::vector<int>& out_pts) {
        int stagnant = 0;
        for (int it = 1; it <= max_iters; ++it) {
            if (total_edges == 0) {
                out_pts = sel;
                min_edges_seen = 0;
                return true;
            }
            if (total_edges < min_edges_seen) { min_edges_seen = total_edges; stagnant = 0; }
            else ++stagnant;
            if (bad.empty()) break;

            // Choose a conflicting vertex u (prefer high conf[u], non-tabu)
            int u = bad[rng() % bad.size()];
            int bs = std::min<int>(12, static_cast<int>(bad.size()));
            double bsc = -1e18;
            for (int t = 0; t < bs; ++t) {
                int cand = bad[rng() % bad.size()];
                double sc = static_cast<double>(conf[cand]) * 5.0
                          - (tabu_out[cand] > it ? 30.0 : 0.0)
                          + 0.5 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
                if (sc > bsc) { bsc = sc; u = cand; }
            }

            rem_v_maint(u);

            // ASPIRATION: If total_edges == 0 AND c0 is non-empty -> INSTANT M_target SOLUTION!!
            if (total_edges == 0 && !c0.empty()) {
                add_v_maint(c0[rng() % c0.size()]);
                out_pts = sel;
                min_edges_seen = 0;
                return true;
            }

            // Pick best v from c0 (if any), else c1 (if any), else c2!
            int best_v = -1;
            if (!c0.empty()) {
                int k = std::min<int>(32, static_cast<int>(c0.size()));
                double best_s = -1e18;
                for (int t = 0; t < k; ++t) {
                    int v = c0[rng() % c0.size()];
                    if (v == u) continue;
                    double s = (tabu_in[v] > it ? -50.0 : 0.0)
                             + bohr_alpha * bohr_w[v]
                             + 0.25 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
                    if (s > best_s) { best_s = s; best_v = v; }
                }
            }
            if (best_v < 0 || (tabu_in[best_v] > it && !c1.empty())) {
                // Also inspect c1
                if (!c1.empty()) {
                    int k = std::min<int>(64, static_cast<int>(c1.size()));
                    double best_s = -1e18;
                    int bv1 = -1;
                    for (int t = 0; t < k; ++t) {
                        int v = c1[rng() % c1.size()];
                        if (v == u) continue;
                        double s = (tabu_in[v] > it ? -50.0 : 0.0)
                                 + bohr_alpha * bohr_w[v]
                                 + 0.35 * (static_cast<double>(rng() & 0xFFFF) / 65536.0);
                        if (s > best_s) { best_s = s; bv1 = v; }
                    }
                    if (bv1 >= 0 && (best_v < 0 || (tabu_in[best_v] > it && tabu_in[bv1] <= it))) {
                        best_v = bv1;
                    }
                }
            }
            if (best_v < 0 && !c2.empty()) {
                best_v = c2[rng() % c2.size()];
            }
            if (best_v < 0) best_v = u;

            add_v_maint(best_v);
            // If we drifted too high in edges, force a quick 2-edge pull-back on next iteration
            int ten = tenure_base + static_cast<int>(rng() % (tenure_base + 11));
            tabu_in[u] = it + ten;
            tabu_out[best_v] = it + (ten / 2 + 2);

            // Occasional gentle 2-edge perturbation if stuck at total_edges==1 for long
            if (total_edges > 16) {
                // Pull back by swapping out worst bad vertex for a c0/c1
                int wu = bad[0];
                for (int b : bad) if (conf[b] > conf[wu]) wu = b;
                rem_v_maint(wu);
                if (!c0.empty()) add_v_maint(c0[rng() % c0.size()]);
                else if (!c1.empty()) add_v_maint(c1[rng() % c1.size()]);
                else add_v_maint(wu);
            }
            if (stagnant > 40000) break;
        }
        return false;
    }
};

// Fast Feasible State for Pure Bohr-Biased Constructive Greedy + Backfill + Tabu
struct FeasState {
    std::vector<uint8_t> in_set, conf;
    std::vector<uint32_t> sum_nb;
    std::vector<int32_t> sel, sel_pos, free_list, free_pos, c1_list, c1_pos, tabu_until;

    FeasState()
        : in_set(N, 0), conf(N, 0), sum_nb(N, 0),
          sel_pos(N, -1), free_pos(N, -1), c1_pos(N, -1), tabu_until(N, 0) {
        sel.reserve(5000); free_list.reserve(N); c1_list.reserve(200000);
        reset();
    }
    void reset() {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf.begin(), conf.end(), 0);
        std::fill(sum_nb.begin(), sum_nb.end(), 0);
        std::fill(sel_pos.begin(), sel_pos.end(), -1);
        std::fill(c1_pos.begin(), c1_pos.end(), -1);
        std::fill(tabu_until.begin(), tabu_until.end(), 0);
        sel.clear(); c1_list.clear();
        free_list.resize(N);
        for (int i = 0; i < N; ++i) { free_list[i] = i; free_pos[i] = i; }
    }
    inline void free_add(int w) { if (free_pos[w] >= 0) return; free_pos[w] = static_cast<int32_t>(free_list.size()); free_list.push_back(w); }
    inline void free_del(int w) { int p = free_pos[w]; if (p < 0) return; int l = free_list.back(); free_list[p] = l; free_pos[l] = p; free_list.pop_back(); free_pos[w] = -1; }
    inline void c1_add(int w) { if (c1_pos[w] >= 0) return; c1_pos[w] = static_cast<int32_t>(c1_list.size()); c1_list.push_back(w); }
    inline void c1_del(int w) { int p = c1_pos[w]; if (p < 0) return; int l = c1_list.back(); c1_list[p] = l; c1_pos[l] = p; c1_list.pop_back(); c1_pos[w] = -1; }

    inline void add_v(int u) {
        free_del(u); c1_del(u); in_set[u] = 1;
        sel_pos[u] = static_cast<int32_t>(sel.size()); sel.push_back(u);
        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]]; const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]]; const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]]; const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];
        for (int i6 = 0; i6 < 3; ++i6) { int v6 = s6[i6];
        for (int i5 = 0; i5 < 3; ++i5) { int v5 = v6 + s5[i5];
        for (int i4 = 0; i4 < 3; ++i4) { int v4 = v5 + s4[i4];
        for (int i3 = 0; i3 < 3; ++i3) { int v3 = v4 + s3[i3];
        for (int i2 = 0; i2 < 3; ++i2) { int v2 = v3 + s2[i2];
        for (int i1 = 0; i1 < 3; ++i1) { int v1 = v2 + s1[i1];
            int ws[3] = {v1 + s0[0], v1 + s0[1], v1 + s0[2]};
            for (int k = 0; k < 3; ++k) {
                int w = ws[k]; uint8_t c = ++conf[w]; sum_nb[w] += static_cast<uint32_t>(u);
                if (c == 1) { if (!in_set[w]) { free_del(w); c1_add(w); } }
                else if (c == 2) c1_del(w);
            }
        }}}}}}
        conf[u]--; sum_nb[u] -= static_cast<uint32_t>(u);
    }

    inline void rem_v(int u) {
        in_set[u] = 0; int p = sel_pos[u]; int l = sel.back();
        sel[p] = l; sel_pos[l] = p; sel.pop_back(); sel_pos[u] = -1;
        const uint8_t* d = DIG[u];
        const int32_t* s0 = STEP[0][d[0]]; const int32_t* s1 = STEP[1][d[1]];
        const int32_t* s2 = STEP[2][d[2]]; const int32_t* s3 = STEP[3][d[3]];
        const int32_t* s4 = STEP[4][d[4]]; const int32_t* s5 = STEP[5][d[5]];
        const int32_t* s6 = STEP[6][d[6]];
        for (int i6 = 0; i6 < 3; ++i6) { int v6 = s6[i6];
        for (int i5 = 0; i5 < 3; ++i5) { int v5 = v6 + s5[i5];
        for (int i4 = 0; i4 < 3; ++i4) { int v4 = v5 + s4[i4];
        for (int i3 = 0; i3 < 3; ++i3) { int v3 = v4 + s3[i3];
        for (int i2 = 0; i2 < 3; ++i2) { int v2 = v3 + s2[i2];
        for (int i1 = 0; i1 < 3; ++i1) { int v1 = v2 + s1[i1];
            int ws[3] = {v1 + s0[0], v1 + s0[1], v1 + s0[2]};
            for (int k = 0; k < 3; ++k) {
                int w = ws[k]; uint8_t c = --conf[w]; sum_nb[w] -= static_cast<uint32_t>(u);
                if (c == 0) { if (!in_set[w] && w != u) { c1_del(w); free_add(w); } }
                else if (c == 1) { if (!in_set[w] && w != u) c1_add(w); }
            }
        }}}}}}
        conf[u]++; sum_nb[u] += static_cast<uint32_t>(u); free_add(u);
    }

    void build_bohr_greedy(const std::vector<float>& bohr_w, std::mt19937_64& rng, double noise) {
        reset();
        float mn = 1e30f, mx = -1e30f;
        for (int u = 0; u < N; ++u) { if (bohr_w[u] < mn) mn = bohr_w[u]; if (bohr_w[u] > mx) mx = bohr_w[u]; }
        float range = std::max(1e-6f, mx - mn);
        constexpr int BINS = 512;
        std::vector<std::vector<int>> buckets(BINS);
        for (int b = 0; b < BINS; ++b) buckets[b].reserve(N / BINS + 64);
        double inv_r = (BINS - 1) / (range + noise + 1e-9);
        for (int u = 0; u < N; ++u) {
            double r = static_cast<double>(rng() & 0xFFFF) / 65536.0;
            int bi = static_cast<int>(((bohr_w[u] - mn) + noise * r) * inv_r);
            if (bi < 0) bi = 0; if (bi >= BINS) bi = BINS - 1;
            buckets[bi].push_back(u);
        }
        for (int b = BINS - 1; b >= 0; --b) {
            auto& bk = buckets[b];
            for (size_t i = bk.size(); i > 1; --i) std::swap(bk[i - 1], bk[rng() % i]);
            for (int u : bk) if (conf[u] == 0 && !in_set[u]) add_v(u);
        }
        while (!free_list.empty()) add_v(free_list.back());
    }

    int try_all_1to2() {
        int gains = 0;
        std::vector<int> snap = sel, cands;
        cands.reserve(128);
        for (int s : snap) {
            if (!in_set[s]) continue;
            cands.clear();
            const uint8_t* d = DIG[s];
            const int32_t* s0 = STEP[0][d[0]]; const int32_t* s1 = STEP[1][d[1]];
            const int32_t* s2 = STEP[2][d[2]]; const int32_t* s3 = STEP[3][d[3]];
            const int32_t* s4 = STEP[4][d[4]]; const int32_t* s5 = STEP[5][d[5]];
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
            for (int i = 0; i < k && ba < 0; ++i)
                for (int j = i + 1; j < k; ++j)
                    if (!is_adj(cands[i], cands[j])) { ba = cands[i]; bb = cands[j]; break; }
            if (ba >= 0) {
                rem_v(s); add_v(ba); add_v(bb);
                while (!free_list.empty()) add_v(free_list.back());
                ++gains;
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
                if (static_cast<int>(sel.size()) > best_sz) { best_sz = static_cast<int>(sel.size()); best_out = sel; }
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
                if (static_cast<int>(sel.size()) > best_sz) { best_sz = static_cast<int>(sel.size()); best_out = sel; }
            }
        }
        return best_sz;
    }
};

int main(int argc, char** argv) {
    init_tables();
    std::string wit_dir = (argc > 1) ? argv[1] : ".";
    std::string s3686_path = (argc > 2) ? argv[2] : "";
    std::string modes_path = (argc > 3) ? argv[3] : "";
    int run_secs = (argc > 4) ? std::stoi(argv[4]) : 90;
    int n_threads = (argc > 5) ? std::stoi(argv[5]) : 8;

    auto s3686 = load_witness(s3686_path);
    auto modes = load_modes(modes_path);
    std::vector<std::vector<int>> seeds;
    seeds.push_back(s3686);
    for (const std::string& fn : {
        "witness_p2_t4_r6_M3686.txt",
        "witness_p2_t5_r9_M3686.txt",
        "witness_p2_t5_r3_M3686.txt",
        "witness_p2_t1_r12_M3686.txt",
        "witness_pure40_BEST_M3666.txt",
    }) {
        auto v = load_witness(wit_dir + "/" + fn);
        if (v.size() >= 3660 && verify_indset(v)) seeds.push_back(v);
    }
    std::cout << "solver3: loaded " << seeds.size() << " verified basins, " << modes.size() << " Bohr modes.\n" << std::flush;

    std::mt19937_64 init_rng(42);
    auto base_bw = eval_modes(modes, 0.0, init_rng);

    std::mutex io_mtx;
    std::atomic<int> best_record{3686};
    std::atomic<int> best_pure{0};
    std::atomic<int64_t> min_edges_3687{999};
    std::atomic<int64_t> infeas_runs{0};
    std::atomic<int64_t> pure_runs{0};
    std::vector<int> best_pts = s3686;

    auto t_end = std::chrono::steady_clock::now() + std::chrono::seconds(run_secs);
    std::vector<std::thread> threads;
    for (int tid = 0; tid < n_threads; ++tid) {
        threads.emplace_back([&, tid]() {
            std::mt19937_64 rng(0x30363687ULL + 777781ULL * (tid + 1));
            if (tid < 4) {
                // TRACK A: Pure from-scratch K-mode Bohr-biased constructive greedy + backfill + tabu!
                FeasState fst;
                while (std::chrono::steady_clock::now() < t_end) {
                    double pjit = (tid == 0) ? 0.0 : (tid == 1 ? 0.08 : (tid == 2 ? 0.16 : 0.28));
                    auto bw = eval_modes(modes, pjit, rng);
                    double noise = (tid == 0) ? (0.8 + 1.8 * (static_cast<double>(rng() & 0xFFFF) / 65536.0))
                                              : (0.4 + 2.8 * (static_cast<double>(rng() & 0xFFFF) / 65536.0));
                    fst.build_bohr_greedy(bw, rng, noise);
                    int gsz = static_cast<int>(fst.sel.size());
                    fst.try_all_1to2();
                    int bsz = static_cast<int>(fst.sel.size());
                    std::vector<int> bpts = fst.sel;
                    fst.tabu_plateau(120000, rng, bw, 0.30, 28, 36, bpts, bsz);
                    fst.try_all_1to2();
                    if (static_cast<int>(fst.sel.size()) > bsz) { bsz = static_cast<int>(fst.sel.size()); bpts = fst.sel; }
                    // Polish with zero-Bohr tabu if >= 3650!
                    if (bsz >= 3650) {
                        fst.tabu_plateau(100000, rng, bw, 0.0, 22, 48, bpts, bsz);
                        fst.try_all_1to2();
                        if (static_cast<int>(fst.sel.size()) > bsz) { bsz = static_cast<int>(fst.sel.size()); bpts = fst.sel; }
                    }
                    int64_t rnum = ++pure_runs;
                    if (bsz > best_pure.load() && verify_indset(bpts)) {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        if (bsz > best_pure.load()) {
                            best_pure.store(bsz);
                            int i3686 = intersect_size(bpts, s3686);
                            std::cout << "[PURE_K tid=" << tid << " r=" << rnum << "] NEW SCRATCH BEST M=" << bsz
                                      << " (greedy=" << gsz << " pjit=" << pjit << " noise=" << noise
                                      << " isect_3686=" << i3686 << ")\n" << std::flush;
                            save_witness(wit_dir + "/witness_s3_pure_M" + std::to_string(bsz) + "_i" + std::to_string(i3686) + ".txt",
                                         bpts, "Pure K-mode Bohr greedy+tabu M=" + std::to_string(bsz) + " greedy=" + std::to_string(gsz));
                            if (bsz >= 3670) seeds.push_back(bpts);
                        }
                    } else if (bsz >= 3670 && verify_indset(bpts)) {
                        int i3686 = intersect_size(bpts, s3686);
                        if (i3686 <= 3200) {
                            std::lock_guard<std::mutex> lk(io_mtx);
                            std::cout << "[PURE_K DIV tid=" << tid << "] M=" << bsz << " isect_3686=" << i3686 << "\n" << std::flush;
                            save_witness(wit_dir + "/witness_s3_pure_div_M" + std::to_string(bsz) + "_i" + std::to_string(i3686) + ".txt",
                                         bpts, "Pure K-mode diverse M=" + std::to_string(bsz) + " isect_3686=" + std::to_string(i3686));
                        }
                    }
                    if (bsz > best_record.load() && verify_indset(bpts)) {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        if (bsz > best_record.load()) {
                            best_record.store(bsz);
                            best_pts = bpts;
                            std::cout << "\n*** [PURE_K RECORD!] M=" << bsz << " ***\n\n" << std::flush;
                            save_witness(wit_dir + "/witness_RECORD_M" + std::to_string(bsz) + ".txt",
                                         bpts, "NEW RECORD M=" + std::to_string(bsz) + " pure K-mode Bohr!");
                        }
                    }
                }
            } else {
                // TRACK B: Infeasible M_target = best_record + 1 exact c0/c1-guided min-conflict tabu!
                ExactInfeasState ist;
                std::vector<int> found_pts;
                while (std::chrono::steady_clock::now() < t_end) {
                    int tgt = best_record.load() + 1;
                    std::vector<int> base;
                    {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        base = seeds[rng() % seeds.size()];
                    }
                    ist.load_and_pad(base, tgt, rng);
                    int64_t me = 999;
                    double ba = (tid == 4) ? 0.0 : (tid == 5 ? 0.02 : (tid == 6 ? 0.06 : 0.0));
                    int ten = 15 + static_cast<int>(rng() % 55);
                    bool ok = ist.run_tabu(200000, rng, base_bw, ba, ten, me, found_pts);
                    int64_t rnum = ++infeas_runs;
                    if (me < min_edges_3687.load() && tgt == 3687) {
                        min_edges_3687.store(me);
                        std::lock_guard<std::mutex> lk(io_mtx);
                        std::cout << "[INFEAS_EXACT tid=" << tid << " r=" << rnum << "] M=3687 min_edges=" << me << "\n" << std::flush;
                    }
                    if (ok && verify_indset(found_pts)) {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        int sz = static_cast<int>(found_pts.size());
                        if (sz > best_record.load()) {
                            best_record.store(sz);
                            best_pts = found_pts;
                            int i3686 = intersect_size(found_pts, s3686);
                            std::cout << "\n*** [INFEAS_EXACT BREAKTHROUGH!] M=" << sz << " (isect_3686=" << i3686 << ") ***\n\n" << std::flush;
                            save_witness(wit_dir + "/witness_RECORD_M" + std::to_string(sz) + ".txt",
                                         found_pts, "NEW RECORD M=" + std::to_string(sz) + " exact c0/c1 min-conflict tabu!");
                        }
                    }
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    std::cout << "\n=== SOLVER3 DONE ===\n"
              << "best_record=" << best_record.load()
              << " | M=3687 min_edges=" << min_edges_3687.load()
              << " | infeas_runs=" << infeas_runs.load()
              << " | pure_runs=" << pure_runs.load()
              << " | best_pure=" << best_pure.load() << "\n" << std::flush;
    return 0;
}
