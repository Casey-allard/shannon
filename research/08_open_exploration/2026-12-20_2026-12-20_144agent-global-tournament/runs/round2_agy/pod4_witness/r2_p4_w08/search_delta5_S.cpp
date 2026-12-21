// Targeted ultra-fast SA search for S in C_7^3 \boxtimes Cbar_5 maximizing
// EXACT lift score against W = [26, 341, 8, 359, 8] (12143's EXACT W0..W4!).
// Specifically looks for ANY S with score >= 12144 (e.g., s0=s1, s1+s3=33, s2+s4-s3 >= 5 => 12151+!)
// Uses BOTH random restarts AND warm-start perturbations of 12143's own S70!
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

static constexpr int N3 = 343;
static constexpr int S_CONF[5][3] = {
    {0, 2, 3}, {1, 3, 4}, {2, 4, 0}, {3, 0, 1}, {4, 1, 2}
};

struct SState {
    vector<vector<int>> nbrs;
    array<uint8_t, 5 * N3> in_set{};
    array<uint16_t, 5 * N3> c_cnt{};
    vector<int> list_v;
    array<int, 5 * N3> pos_v;
    array<int, 5> csz{};

    void init_graph() {
        nbrs.assign(N3, {});
        for (int u = 0; u < N3; u++) {
            int x0 = u / 49, x1 = (u / 7) % 7, x2 = u % 7;
            for (int a = -1; a <= 1; a++)
                for (int b = -1; b <= 1; b++)
                    for (int c = -1; c <= 1; c++)
                        nbrs[u].push_back(((x0+a+7)%7)*49 + ((x1+b+7)%7)*7 + ((x2+c+7)%7));
        }
        clear();
    }
    void clear() {
        in_set.fill(0); c_cnt.fill(0); pos_v.fill(-1);
        list_v.clear(); csz = {0,0,0,0,0};
    }
    inline bool is_free(int c, int u) const {
        if (in_set[c * N3 + u]) return false;
        return c_cnt[S_CONF[c][0] * N3 + u] == 0
            && c_cnt[S_CONF[c][1] * N3 + u] == 0
            && c_cnt[S_CONF[c][2] * N3 + u] == 0;
    }
    inline void add(int c, int u) {
        int idx = c * N3 + u;
        in_set[idx] = 1; pos_v[idx] = (int)list_v.size(); list_v.push_back(idx);
        csz[c]++;
        int base = c * N3;
        for (int v : nbrs[u]) c_cnt[base + v]++;
    }
    inline void rem(int c, int u) {
        int idx = c * N3 + u;
        in_set[idx] = 0;
        int p = pos_v[idx], last = list_v.back();
        list_v[p] = last; pos_v[last] = p; list_v.pop_back(); pos_v[idx] = -1;
        csz[c]--;
        int base = c * N3;
        for (int v : nbrs[u]) c_cnt[base + v]--;
    }
    inline int score_w(const array<int, 5>& w) const {
        return w[0]*csz[0] + w[1]*csz[1] + w[2]*csz[2] + w[3]*csz[3] + w[4]*csz[4];
    }
    // Check true Delta when s0+s3=33 and s1+s3=33
    inline int delta_val() const { return csz[2] + csz[4] - csz[3]; }
    bool verify() const {
        for (int idx : list_v) {
            int c = idx / N3, u = idx % N3;
            for (int k = 0; k < 3; k++) {
                int cc = S_CONF[c][k];
                if (c_cnt[cc * N3 + u] != (cc == c ? 1 : 0)) return false;
            }
        }
        return true;
    }
    void greedy_fill_from(const vector<int>& removed, const array<int, 5>& w, mt19937_64& rng) {
        static thread_local array<uint32_t, 5 * N3> seen{};
        static thread_local uint32_t stamp = 0;
        stamp++;
        if (stamp == 0) { seen.fill(0); stamp = 1; }
        vector<int> cands;
        cands.reserve(256);
        for (int ridx : removed) {
            int rc = ridx / N3, ru = ridx % N3;
            for (int k = 0; k < 3; k++) {
                int cc = S_CONF[rc][k];
                int base = cc * N3;
                for (int v : nbrs[ru]) {
                    int cand = base + v;
                    if (seen[cand] != stamp && is_free(cc, v)) { seen[cand] = stamp; cands.push_back(cand); }
                }
            }
        }
        if (cands.size() > 1) {
            shuffle(cands.begin(), cands.end(), rng);
            sort(cands.begin(), cands.end(), [&](int a, int b) { return w[a / N3] > w[b / N3]; });
        }
        for (int cand : cands) if (is_free(cand / N3, cand % N3)) add(cand / N3, cand % N3);
    }
};

static void save_lift_from_12143W(const string& out_path, const vector<int>& S_list, const string& seed_12143_path) {
    // Load W from seed_12143_c5.txt
    array<vector<array<int, 5>>, 5> W;
    ifstream in(seed_12143_path);
    string tag; int ns, nw;
    in >> tag >> ns;
    for (int i = 0; i < ns; i++) { int a,b,c,d; in >> a >> b >> c >> d; }
    in >> tag >> nw;
    for (int i = 0; i < nw; i++) {
        int c, y0, y1, y2, y3, y4;
        in >> c >> y0 >> y1 >> y2 >> y3 >> y4;
        W[c].push_back({y0, y1, y2, y3, y4});
    }
    ofstream out(out_path);
    int total = 0;
    for (int idx : S_list) total += (int)W[idx / N3].size();
    out << "# d=8 WINNING C5 catalyst lift size=" << total << "\n";
    for (int idx : S_list) {
        int c = idx / N3, u = idx % N3;
        int x0 = u / 49, x1 = (u / 7) % 7, x2 = u % 7;
        for (auto& y : W[c]) {
            out << x0 << " " << x1 << " " << x2 << " "
                << y[0] << " " << y[1] << " " << y[2] << " " << y[3] << " " << y[4] << "\n";
        }
    }
}

int main(int argc, char** argv) {
    string seed_path = argv[1];
    string out_path = argv[2];
    int restarts = (argc > 3) ? stoi(argv[3]) : 400;
    int steps = (argc > 4) ? stoi(argv[4]) : 250000;
    uint64_t rng_seed = (argc > 5) ? stoull(argv[5]) : 888888ULL;

    // Load seed S70
    vector<int> s70;
    {
        ifstream in(seed_path);
        string tag; int ns;
        in >> tag >> ns;
        for (int i = 0; i < ns; i++) {
            int x0, x1, x2, c; in >> x0 >> x1 >> x2 >> c;
            s70.push_back(c * N3 + x0 * 49 + x1 * 7 + x2);
        }
    }

    // Use EXACT 12143 W weights: [26, 341, 8, 359, 8]
    // Plus penalty mode: objective = 100*(s0+s3-33) + 100*(s1+s3-33) + 20*(s2+s4-s3)
    // Wait: in exact mode, 26*s0+341*s1+8*s2+359*s3+8*s4 IS already exact!
    // Notice whenever s0+s3=33 and s1+s3=33, exact = 12111 + 8*(s2+s4-s3).
    // If we add slight emphasis on (s2, s4) via W=[26,341,8,359,8] exact, any score > 12143 WINS IMMEDIATELY!
    const array<int, 5> w_exact = {26, 341, 8, 359, 8};

    SState st;
    st.init_graph();
    mt19937_64 rng(rng_seed);
    uniform_real_distribution<double> u01(0.0, 1.0);

    int best_exact = 0;
    vector<int> best_list;
    array<int, 5> best_sz{};
    int best_delta_valid = -999;

    // Also run pure-warm perturbations of S70 with different temps!
    vector<int> confs;
    confs.reserve(32);

    for (int r = 0; r < restarts; r++) {
        st.clear();
        bool warm = (r % 3 == 0);
        if (warm) {
            for (int idx : s70) st.add(idx / N3, idx % N3);
            // Random kick: remove 4..10 random vertices from S70 and refill!
            int nk = 4 + (int)(rng() % 10);
            vector<int> remv;
            for (int i = 0; i < nk && !st.list_v.empty(); i++) {
                int idx = st.list_v[rng() % st.list_v.size()];
                remv.push_back(idx);
                st.rem(idx / N3, idx % N3);
            }
            st.greedy_fill_from(remv, w_exact, rng);
        } else {
            vector<int> perm(5 * N3);
            iota(perm.begin(), perm.end(), 0);
            shuffle(perm.begin(), perm.end(), rng);
            // Random target 'a' in 1..16 (so we explore ALL s3 = 33-a!)
            int mode = r % 4;
            if (mode == 1) {
                // First fill S1 and S3 (actually S3 first with bias), then S0, S2, S4
                for (int c : {3, 1, 0, 2, 4}) {
                    for (int u = 0; u < N3; u++) {
                        int ru = (int)(rng() % N3);
                        if (st.is_free(c, ru)) st.add(c, ru);
                    }
                }
            }
            for (int idx : perm) if (st.is_free(idx / N3, idx % N3)) st.add(idx / N3, idx % N3);
        }

        // Use a slightly varied surrogate weight to navigate the rugged landscape,
        // ALWAYS evaluating TRUE exact score against [26, 341, 8, 359, 8]!
        int sw_mode = r % 5;
        array<int, 5> w_sur = w_exact;
        if (sw_mode == 1) w_sur = {26, 341, 10, 359, 10};
        else if (sw_mode == 2) w_sur = {26, 341, 12, 359, 12};
        else if (sw_mode == 3) w_sur = {30, 337, 11, 356, 11};
        else if (sw_mode == 4) w_sur = {26, 341, 8, 359, 8};

        int cur_sur = st.score_w(w_sur);
        int cur_ex = st.score_w(w_exact);
        double T0 = warm ? 40.0 : 120.0;
        double T1 = 0.6;

        for (int step = 0; step < steps; step++) {
            double frac = (double)step / max(1, steps - 1);
            double T = T0 * pow(T1 / T0, frac);

            int c = (int)(rng() % 5);
            int u = (int)(rng() % N3);
            if (st.in_set[c * N3 + u]) continue;

            confs.clear();
            for (int k = 0; k < 3; k++) {
                int cc = S_CONF[c][k];
                int base = cc * N3;
                if (st.c_cnt[base + u] == 0) continue;
                for (int v : st.nbrs[u]) if (st.in_set[base + v]) confs.push_back(base + v);
            }
            if (confs.size() > 5 && u01(rng) > 0.12) continue;

            int prev_sur = cur_sur;
            for (int ridx : confs) st.rem(ridx / N3, ridx % N3);
            st.add(c, u);
            size_t mark = st.list_v.size();
            st.greedy_fill_from(confs, w_sur, rng);

            int nxt_sur = st.score_w(w_sur);
            int delta = nxt_sur - prev_sur;
            if (delta >= 0 || u01(rng) < exp((double)delta / T)) {
                cur_sur = nxt_sur;
                cur_ex = st.score_w(w_exact);
                // Check exact score AND check Delta for s0+s3=33, s1+s3=33!
                if (cur_ex > best_exact) {
                    best_exact = cur_ex;
                    best_sz = st.csz;
                    best_list = st.list_v;
                    cout << "  [r=" << r << " step=" << step << " warm=" << warm << "] NEW BEST EXACT=" << best_exact
                         << " ok=" << st.verify()
                         << " sz=[" << best_sz[0] << "," << best_sz[1] << "," << best_sz[2] << "," << best_sz[3] << "," << best_sz[4] << "]"
                         << " Delta=" << st.delta_val() << "\n" << flush;
                    if (best_exact >= 12144) {
                        save_lift_from_12143W(out_path, best_list, seed_path);
                        cout << "  *** BOOM!! SAVED d=8 RECORD M=" << best_exact << " TO " << out_path << " ***\n" << flush;
                    }
                }
                if (st.csz[0] + st.csz[3] == 33 && st.csz[1] + st.csz[3] == 33) {
                    int dv = st.delta_val();
                    if (dv > best_delta_valid) {
                        best_delta_valid = dv;
                        cout << "  [r=" << r << " step=" << step << "] NEW VALID DELTA=" << dv
                             << " (score=" << (12111 + 8*dv) << ")"
                             << " sz=[" << st.csz[0] << "," << st.csz[1] << "," << st.csz[2] << "," << st.csz[3] << "," << st.csz[4] << "]\n" << flush;
                    }
                }
            } else {
                while (st.list_v.size() > mark) { int aidx = st.list_v.back(); st.rem(aidx / N3, aidx % N3); }
                st.rem(c, u);
                for (int ridx : confs) st.add(ridx / N3, ridx % N3);
            }
        }
        if ((r + 1) % 25 == 0) {
            cout << "[progress r=" << (r + 1) << "/" << restarts << " best_exact=" << best_exact << " best_delta=" << best_delta_valid << "]\n" << flush;
        }
    }
    cout << "DONE. best_exact=" << best_exact << " best_delta_valid=" << best_delta_valid
         << " sz=[" << best_sz[0] << "," << best_sz[1] << "," << best_sz[2] << "," << best_sz[3] << "," << best_sz[4] << "]\n";
    return 0;
}
