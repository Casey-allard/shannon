// z75_c5_opt.cpp — Fast C++ optimizer for C_5-compatible 5-tuples (F0, F1, F2, F3, F4) in Z_7^5 (16,807 vertices).
// Maximizes sum_{i=0..4} w[i] * |F_i| subject to:
//   - Each F_i is an independent set in C_7^5
//   - No C_7^5 edges between F_i and F_{(i+1) mod 5} (so adjacent colors can sit on the same p in C_7^3)
//   - Adjacent pairs (F_i, F_{i+1}) disjoint? We enforce NO vertex in both F_i and F_{i+1} (enforced automatically by self+adj conflict!).
// WAIT: If v in F_i and v in F_{i+1}, they share p in C_7^3, so v is a CONFLICT (dist=0 <= 1) between F_i and F_{i+1}!
// Thus enforcing NO C_7^5 closed-neighborhood overlap (Lee <= 1) between F_i and F_{i+1} guarantees BOTH compatibility AND disjointness!
// Wait: in 12,143, F0..F4 are compatible along C_5 edges (F0-F1-F4-F2-F3-F0) -> NO edges between F_i and F_{i+1}!
// Let's double check! YES: cov[(i-1)%5][v] == 0 && cov[i][v] == 0 && cov[(i+1)%5][v] == 0!
// ANY such 5-tuple lifts IMMEDIATELY with ANY C5_bar x C7^3 independent set S to an EXACT zero-conflict independent set in C_7^8!

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int D5 = 5;
static constexpr int Q = 7;
static constexpr int N5 = 16807; // 7^5
static constexpr int POW5[D5] = {2401, 343, 49, 7, 1};
static uint8_t PREV7[Q], NEXT7[Q], LEE7[Q][Q];
static std::vector<std::array<int, 243>> NB; // closed neighborhood of each vertex in Z_7^5

static void init5() {
    for (int a = 0; a < Q; ++a) {
        PREV7[a] = (a + 6) % 7;
        NEXT7[a] = (a + 1) % 7;
        for (int b = 0; b < Q; ++b) {
            int d = std::abs(a - b);
            LEE7[a][b] = (uint8_t)std::min(d, 7 - d);
        }
    }
    NB.resize(N5);
    for (int idx = 0; idx < N5; ++idx) {
        int c[D5];
        int t = idx;
        for (int j = D5 - 1; j >= 0; --j) { c[j] = t % 7; t /= 7; }
        int opts[D5][3];
        for (int j = 0; j < D5; ++j) {
            opts[j][0] = PREV7[c[j]] * POW5[j];
            opts[j][1] = c[j] * POW5[j];
            opts[j][2] = NEXT7[c[j]] * POW5[j];
        }
        int k = 0;
        for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
        for (int e = 0; e < 3; ++e)
        for (int f = 0; f < 3; ++f) {
            int base = opts[0][a] + opts[1][b] + opts[2][e] + opts[3][f];
            NB[idx][k++] = base + opts[4][0];
            NB[idx][k++] = base + opts[4][1];
            NB[idx][k++] = base + opts[4][2];
        }
    }
}

struct State5 {
    std::array<std::array<uint8_t, N5>, 5> inF{};
    std::array<std::array<int16_t, N5>, 5> cov{}; // cov[c][v] = # u in F_c with u ~ v (closed!)
    std::array<int, 5> sz{};
    std::array<int, 5> w{};

    void clear() {
        for (int c = 0; c < 5; ++c) {
            inF[c].fill(0);
            cov[c].fill(0);
            sz[c] = 0;
        }
    }
    inline bool can_add(int c, int v) const {
        return !inF[c][v]
            && cov[c][v] == 0
            && cov[(c + 4) % 5][v] == 0
            && cov[(c + 1) % 5][v] == 0;
    }
    inline void add(int c, int v) {
        inF[c][v] = 1;
        ++sz[c];
        for (int u : NB[v]) ++cov[c][u];
    }
    inline void rem(int c, int v) {
        inF[c][v] = 0;
        --sz[c];
        for (int u : NB[v]) --cov[c][u];
    }
    inline int score() const {
        int s = 0;
        for (int c = 0; c < 5; ++c) s += w[c] * sz[c];
        return s;
    }
    int verify() const {
        int bad = 0;
        for (int c = 0; c < 5; ++c) {
            for (int v = 0; v < N5; ++v) {
                if (!inF[c][v]) continue;
                if (cov[c][v] != 1) ++bad;
                if (cov[(c + 4) % 5][v] != 0) ++bad;
                if (cov[(c + 1) % 5][v] != 0) ++bad;
            }
        }
        return bad;
    }
};

static int enc5(const std::array<int, 5>& c) {
    int x = 0;
    for (int j = 0; j < 5; ++j) x = x * 7 + c[j];
    return x;
}

static void save_tuple(const std::string& path, const State5& st, int best_val) {
    std::ofstream out(path);
    out << "# C5-compat 5-tuple in Z_7^5 score=" << best_val
        << " sz=[" << st.sz[0] << "," << st.sz[1] << "," << st.sz[2]
        << "," << st.sz[3] << "," << st.sz[4] << "]\n";
    for (int c = 0; c < 5; ++c) {
        for (int v = 0; v < N5; ++v) {
            if (!st.inF[c][v]) continue;
            int t = v; int a[5];
            for (int j = 4; j >= 0; --j) { a[j] = t % 7; t /= 7; }
            out << c;
            for (int j = 0; j < 5; ++j) out << ' ' << a[j];
            out << '\n';
        }
    }
}

static State5 load_init_from_file(const std::string& path, const std::array<int, 5>& w) {
    State5 st;
    st.w = w;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        int c; std::array<int, 5> a;
        if (iss >> c >> a[0] >> a[1] >> a[2] >> a[3] >> a[4]) {
            int v = enc5(a);
            if (st.can_add(c, v)) st.add(c, v);
        }
    }
    return st;
}

static void optimize_tuple(const std::string& label, const State5& init_st,
                           const std::array<int, 5>& w, int seconds, uint64_t seed,
                           bool from_scratch, const std::string& out_path) {
    std::mt19937_64 rng(seed);
    State5 st = init_st;
    st.w = w;
    if (from_scratch) {
        st.clear();
        // Greedy seed from random order
        std::vector<int> ord(N5);
        std::iota(ord.begin(), ord.end(), 0);
        // Priority color order by weight
        std::vector<int> cols = {0, 1, 2, 3, 4};
        std::sort(cols.begin(), cols.end(), [&](int a, int b) { return w[a] > w[b]; });
        std::shuffle(ord.begin(), ord.end(), rng);
        for (int c : cols) {
            for (int v : ord) {
                if (st.can_add(c, v)) st.add(c, v);
            }
        }
    }

    int best_val = st.score();
    State5 best_st = st;
    auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(seconds);
    auto t0 = std::chrono::steady_clock::now();

    std::vector<std::pair<int, int>> ejected;
    std::vector<std::pair<int, int>> added;
    ejected.reserve(32);
    added.reserve(64);
    int64_t steps = 0, accepts = 0;

    while (std::chrono::steady_clock::now() < deadline) {
        ++steps;
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        double frac = std::min(1.0, elapsed / seconds);
        // Multi-cycle reheat SA
        double cyc = std::fmod(frac * 4.0, 1.0);
        double T = 65.0 * std::pow(0.02, cyc);

        // Pick a random color c and vertex v not in F_c
        int c = (int)(rng() % 5);
        int v = (int)(rng() % N5);
        if (st.inF[c][v]) continue;

        // Gather all conflicting vertices in F_{c-1}, F_c, F_{c+1}
        int c_prev = (c + 4) % 5, c_next = (c + 1) % 5;
        int nconf = st.cov[c][v] + st.cov[c_prev][v] + st.cov[c_next][v];
        if (nconf > 6) continue;

        ejected.clear();
        int delta = w[c];
        for (int u : NB[v]) {
            if (st.inF[c][u]) { ejected.push_back({c, u}); delta -= w[c]; }
            if (st.inF[c_prev][u]) { ejected.push_back({c_prev, u}); delta -= w[c_prev]; }
            if (st.inF[c_next][u]) { ejected.push_back({c_next, u}); delta -= w[c_next]; }
        }
        // Quick skip if way too negative before refill
        if (delta < -400 && (rng() % 4) != 0) continue;

        // Apply eject + add v
        for (auto [ec, eu] : ejected) st.rem(ec, eu);
        st.add(c, v);

        // Collect candidate newly-free pairs (cc, z) in neighborhood of ejected
        added.clear();
        for (auto [ec, eu] : ejected) {
            int p_c = (ec + 4) % 5, n_c = (ec + 1) % 5;
            for (int z : NB[eu]) {
                if (st.can_add(ec, z)) added.push_back({ec, z});
                if (st.can_add(p_c, z)) added.push_back({p_c, z});
                if (st.can_add(n_c, z)) added.push_back({n_c, z});
            }
        }
        // Sort candidates descending by weight (with tiny random tiebreak)
        std::vector<int> did_add;
        if (!added.empty()) {
            if (added.size() > 1) {
                std::sort(added.begin(), added.end(), [&](auto a, auto b) {
                    return w[a.first] > w[b.first];
                });
            }
            for (size_t i = 0; i < added.size(); ++i) {
                auto [ac, az] = added[i];
                if (st.can_add(ac, az)) {
                    st.add(ac, az);
                    delta += w[ac];
                    did_add.push_back((int)i);
                }
            }
        }

        bool accept = (delta >= 0) || (std::exp((double)delta / T) > (double)(rng() & 0xFFFFF) / 1048576.0);
        if (accept) {
            ++accepts;
            int sc = st.score();
            if (sc > best_val) {
                best_val = sc;
                best_st = st;
                std::cout << "  [" << label << "] NEW BEST score=" << best_val
                          << " sz=[" << st.sz[0] << "," << st.sz[1] << "," << st.sz[2]
                          << "," << st.sz[3] << "," << st.sz[4] << "] bad=" << st.verify()
                          << " step=" << steps << std::endl;
                save_tuple(out_path, best_st, best_val);
            }
        } else {
            for (int i : did_add) st.rem(added[i].first, added[i].second);
            st.rem(c, v);
            for (auto [ec, eu] : ejected) st.add(ec, eu);
        }
    }
    std::cout << "DONE [" << label << "]: best=" << best_val
              << " sz=[" << best_st.sz[0] << "," << best_st.sz[1] << "," << best_st.sz[2]
              << "," << best_st.sz[3] << "," << best_st.sz[4] << "]"
              << " bad=" << best_st.verify()
              << " steps=" << steps << " accepts=" << accepts << std::endl;
}

int main(int argc, char** argv) {
    init5();
    if (argc < 2) return 1;
    std::string init_path = argv[1];
    std::string out_dir = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w07";
    // Weights of 12,143 catalyst: [F0(26), F1(341), F4(8), F2(359), F3(8)] -> n=[5, 5, 22, 28, 10]
    std::array<int, 5> w12143 = {5, 5, 22, 28, 10};
    State5 init_st = load_init_from_file(init_path, w12143);
    std::cout << "Loaded init score=" << init_st.score()
              << " sz=[" << init_st.sz[0] << "," << init_st.sz[1] << "," << init_st.sz[2]
              << "," << init_st.sz[3] << "," << init_st.sz[4] << "]"
              << " bad=" << init_st.verify() << std::endl;
    optimize_tuple("seed_12143", init_st, w12143, 25, 4242, false, out_dir + "/best_tuple_12143.txt");
    optimize_tuple("scratch_w12143", init_st, w12143, 15, 7777, true, out_dir + "/best_tuple_scratch.txt");
    return 0;
}
