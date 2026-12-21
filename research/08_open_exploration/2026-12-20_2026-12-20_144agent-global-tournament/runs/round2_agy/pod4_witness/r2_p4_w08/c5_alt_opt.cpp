// Alternating & targeted weighted SA optimizer for C_7^3 \boxtimes C_5 <-> Cbar_5 \boxtimes C_7^5
// Directly attacks the exact decomposition of d8_stage21_12143 (score=12143) to push >= 12144.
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
static constexpr int N5 = 16807;
static constexpr int POW5[5] = {2401, 343, 49, 7, 1};
static constexpr int POW3[3] = {49, 7, 1};

static inline int lee7(int a, int b) {
    int d = a > b ? a - b : b - a;
    return d <= 3 ? d : 7 - d;
}

static inline int cyc5(int a, int b) {
    int d = a > b ? a - b : b - a;
    return d <= 2 ? d : 5 - d;
}

struct C7p {
    int d, n;
    vector<vector<int>> nbrs; // closed neighborhood (size 3^d)
    void init(int d_) {
        d = d_;
        n = 1;
        for (int i = 0; i < d; i++) n *= 7;
        vector<int> p7(d, 1);
        for (int i = d - 2; i >= 0; i--) p7[i] = p7[i + 1] * 7;
        nbrs.assign(n, {});
        vector<int> coords(d);
        for (int u = 0; u < n; u++) {
            int x = u;
            for (int i = d - 1; i >= 0; i--) { coords[i] = x % 7; x /= 7; }
            int sz = 1;
            for (int i = 0; i < d; i++) sz *= 3;
            nbrs[u].reserve(sz);
            for (int m = 0; m < sz; m++) {
                int tmp = m, v = 0;
                for (int i = d - 1; i >= 0; i--) {
                    int s = (tmp % 3) - 1;
                    tmp /= 3;
                    int nc = coords[i] + s;
                    if (nc < 0) nc += 7;
                    else if (nc >= 7) nc -= 7;
                    v += nc * p7[i];
                }
                nbrs[u].push_back(v);
            }
        }
    }
};

// Conflict colors in C_5 (used by W): same c, c+1, c+4 (so non-adjacent pairs in C_5 can overlap in W!)
static constexpr int W_CONF[5][3] = {
    {0, 1, 4}, {1, 2, 0}, {2, 3, 1}, {3, 4, 2}, {4, 0, 3}
};
// Conflict colors in Cbar_5 (used by S): same c, c+2, c+3 (W_CONF u S_CONF = K_5!)
static constexpr int S_CONF[5][3] = {
    {0, 2, 3}, {1, 3, 4}, {2, 4, 0}, {3, 0, 1}, {4, 1, 2}
};

struct State {
    const C7p* g;
    int conf_table[5][3];
    vector<uint8_t> in_set;   // size 5 * n, indexed by c*n + u
    vector<uint16_t> c_cnt;   // number of in_set vertices of color c in N[u]
    vector<int> list_v;       // active vertex indices c*n + u
    vector<int> pos_v;
    array<int, 5> color_sz{};

    void init(const C7p* g_, const int ct[5][3]) {
        g = g_;
        for (int i = 0; i < 5; i++) for (int j = 0; j < 3; j++) conf_table[i][j] = ct[i][j];
        int tot = 5 * g->n;
        in_set.assign(tot, 0);
        c_cnt.assign(tot, 0);
        pos_v.assign(tot, -1);
        list_v.clear();
        color_sz = {0, 0, 0, 0, 0};
    }

    inline bool is_free(int c, int u) const {
        int n = g->n;
        if (in_set[c * n + u]) return false;
        return c_cnt[conf_table[c][0] * n + u] == 0
            && c_cnt[conf_table[c][1] * n + u] == 0
            && c_cnt[conf_table[c][2] * n + u] == 0;
    }

    inline void add(int c, int u) {
        int n = g->n;
        int idx = c * n + u;
        in_set[idx] = 1;
        pos_v[idx] = (int)list_v.size();
        list_v.push_back(idx);
        color_sz[c]++;
        int base = c * n;
        for (int v : g->nbrs[u]) c_cnt[base + v]++;
    }

    inline void rem(int c, int u) {
        int n = g->n;
        int idx = c * n + u;
        in_set[idx] = 0;
        int p = pos_v[idx];
        int last = list_v.back();
        list_v[p] = last;
        pos_v[last] = p;
        list_v.pop_back();
        pos_v[idx] = -1;
        color_sz[c]--;
        int base = c * n;
        for (int v : g->nbrs[u]) c_cnt[base + v]--;
    }

    long long score(const array<long long, 5>& w) const {
        long long s = 0;
        for (int c = 0; c < 5; c++) s += w[c] * color_sz[c];
        return s;
    }

    bool verify() const {
        int n = g->n;
        for (int idx : list_v) {
            int c = idx / n, u = idx % n;
            for (int k = 0; k < 3; k++) {
                int cc = conf_table[c][k];
                int expected = (cc == c) ? 1 : 0;
                if (c_cnt[cc * n + u] != expected) return false;
            }
        }
        return true;
    }

    // Collect conflicting vertices (cc, v) for adding (c, u)
    inline void get_conflicts(int c, int u, vector<int>& out) const {
        out.clear();
        int n = g->n;
        for (int k = 0; k < 3; k++) {
            int cc = conf_table[c][k];
            int base = cc * n;
            if (c_cnt[base + u] == 0) continue;
            for (int v : g->nbrs[u]) {
                if (in_set[base + v]) out.push_back(base + v);
            }
        }
    }

    // Try to fill freed vertices around a set of removed vertices (only neighbors of removed vertices can become free!)
    void greedy_fill_from(const vector<int>& removed, const array<long long, 5>& w, mt19937_64& rng) {
        int n = g->n;
        // Gather unique candidate (c, v) in N[removed]
        // Use a static/reusable timestamp buffer would be faster, keep it simple and fast:
        static thread_local vector<uint32_t> seen;
        static thread_local uint32_t stamp = 0;
        if ((int)seen.size() < 5 * n) seen.assign(5 * n, 0);
        stamp++;
        if (stamp == 0) { fill(seen.begin(), seen.end(), 0); stamp = 1; }

        // Color priority order (descending w[c], random tie-break)
        array<int, 5> corder = {0, 1, 2, 3, 4};
        shuffle(corder.begin(), corder.end(), rng);
        stable_sort(corder.begin(), corder.end(), [&](int a, int b) { return w[a] > w[b]; });

        vector<int> cands;
        cands.reserve(512);
        for (int ridx : removed) {
            int rc = ridx / n, ru = ridx % n;
            for (int k = 0; k < 3; k++) {
                int cc = conf_table[rc][k];
                if (w[cc] <= 0) continue;
                int base = cc * n;
                for (int v : g->nbrs[ru]) {
                    int cand = base + v;
                    if (seen[cand] != stamp && is_free(cc, v)) {
                        seen[cand] = stamp;
                        cands.push_back(cand);
                    }
                }
            }
        }
        // Sort descending weight (with random shuffle first for tie-breaking)
        shuffle(cands.begin(), cands.end(), rng);
        sort(cands.begin(), cands.end(), [&](int a, int b) { return w[a / n] > w[b / n]; });
        for (int cand : cands) {
            int c = cand / n, u = cand % n;
            if (is_free(c, u)) add(c, u);
        }
    }

    // Full scan greedy fill (for init)
    void full_fill(const array<long long, 5>& w, mt19937_64& rng) {
        int n = g->n;
        array<int, 5> corder = {0, 1, 2, 3, 4};
        shuffle(corder.begin(), corder.end(), rng);
        stable_sort(corder.begin(), corder.end(), [&](int a, int b) { return w[a] > w[b]; });
        vector<int> perm(n);
        iota(perm.begin(), perm.end(), 0);
        for (int c : corder) {
            if (w[c] <= 0) continue;
            shuffle(perm.begin(), perm.end(), rng);
            for (int u : perm) {
                if (is_free(c, u)) add(c, u);
            }
        }
    }
};

static long long optimize_state(State& st, const array<long long, 5>& w, int steps, double T0, double T1,
                                mt19937_64& rng, vector<int>& best_list, array<int, 5>& best_csz,
                                bool verbose = false, const string& tag = "") {
    int n = st.g->n;
    uniform_real_distribution<double> u01(0.0, 1.0);
    long long cur = st.score(w);
    long long best = cur;
    best_list = st.list_v;
    best_csz = st.color_sz;

    // Build weighted color sampling distribution biased toward high-weight colors (and all positive)
    vector<int> sample_colors;
    for (int c = 0; c < 5; c++) if (w[c] > 0) sample_colors.push_back(c);
    if (sample_colors.empty()) return best;

    vector<int> confs, removed;
    confs.reserve(32);
    removed.reserve(32);
    vector<int> added;
    added.reserve(32);

    // Precompute color-weight table for fast sampling
    double tot_p = 0;
    array<double, 5> cdf{};
    for (int c = 0; c < 5; c++) {
        // mild bias toward all colors so small-weight colors (like W2, W4) get explored plenty!
        double p = (w[c] > 0) ? (1.0 + 0.05 * w[c]) : 0.0;
        tot_p += p;
        cdf[c] = tot_p;
    }

    int accepted = 0;
    for (int step = 0; step < steps; step++) {
        double frac = (double)step / max(1, steps - 1);
        double T = T0 * pow(T1 / T0, frac);

        // Two move types:
        // (1) Force-add a random (c, u) and remove its conflicts + greedy refill
        // (2) Occasional multi-vertex kick: remove 2..4 vertices in a spatial ball and greedy refill
        int move_roll = (int)(rng() % 100);
        if (move_roll < 90) {
            double r = u01(rng) * tot_p;
            int c = 0;
            while (c < 4 && r > cdf[c]) c++;
            int u = (int)(rng() % n);
            if (st.in_set[c * n + u]) continue;

            st.get_conflicts(c, u, confs);
            if ((int)confs.size() > 5 && u01(rng) > 0.1) continue;

            // Execute move speculatively, revert if rejected
            long long prev = cur;
            removed = confs;
            for (int ridx : removed) st.rem(ridx / n, ridx % n);
            st.add(c, u);

            // Track added vertices in case of revert
            size_t mark = st.list_v.size();
            st.greedy_fill_from(removed, w, rng);

            long long nxt = st.score(w);
            long long delta = nxt - prev;
            if (delta >= 0 || u01(rng) < exp((double)delta / T)) {
                cur = nxt;
                accepted++;
                if (cur > best) {
                    best = cur;
                    best_list = st.list_v;
                    best_csz = st.color_sz;
                    if (verbose) {
                        cout << "  [" << tag << " step=" << step << " T=" << T << "] NEW BEST " << best
                             << " sz=[" << best_csz[0] << "," << best_csz[1] << "," << best_csz[2]
                             << "," << best_csz[3] << "," << best_csz[4] << "]\n" << flush;
                    }
                }
            } else {
                // Undo refill vertices (from end down to mark)
                while (st.list_v.size() > mark) {
                    int aidx = st.list_v.back();
                    st.rem(aidx / n, aidx % n);
                }
                st.rem(c, u);
                for (int ridx : removed) st.add(ridx / n, ridx % n);
            }
        } else {
            // Spatial ball kick around a random active vertex
            if (st.list_v.empty()) continue;
            int seed_idx = st.list_v[rng() % st.list_v.size()];
            int sc = seed_idx / n, su = seed_idx % n;
            removed.clear();
            for (int k = 0; k < 3; k++) {
                int cc = st.conf_table[sc][k];
                int base = cc * n;
                for (int v : st.g->nbrs[su]) {
                    if (st.in_set[base + v]) removed.push_back(base + v);
                }
            }
            if (removed.size() > 8) continue;
            long long prev = cur;
            for (int ridx : removed) st.rem(ridx / n, ridx % n);
            size_t mark = st.list_v.size();
            st.greedy_fill_from(removed, w, rng);
            long long nxt = st.score(w);
            long long delta = nxt - prev;
            if (delta >= 0 || u01(rng) < exp((double)delta / (T * 1.5))) {
                cur = nxt;
                accepted++;
                if (cur > best) {
                    best = cur;
                    best_list = st.list_v;
                    best_csz = st.color_sz;
                    if (verbose) {
                        cout << "  [" << tag << " KICK step=" << step << "] NEW BEST " << best
                             << " sz=[" << best_csz[0] << "," << best_csz[1] << "," << best_csz[2]
                             << "," << best_csz[3] << "," << best_csz[4] << "]\n" << flush;
                    }
                }
            } else {
                while (st.list_v.size() > mark) {
                    int aidx = st.list_v.back();
                    st.rem(aidx / n, aidx % n);
                }
                for (int ridx : removed) st.add(ridx / n, ridx % n);
            }
        }
    }
    return best;
}

static void save_solution(const string& path, const vector<int>& S_list, const vector<int>& W_list) {
    ofstream out(path);
    out << "S " << S_list.size() << "\n";
    for (int idx : S_list) {
        int c = idx / N3, u = idx % N3;
        int x0 = u / 49, x1 = (u / 7) % 7, x2 = u % 7;
        out << x0 << " " << x1 << " " << x2 << " " << c << "\n";
    }
    out << "W " << W_list.size() << "\n";
    for (int idx : W_list) {
        int c = idx / N5, u = idx % N5;
        int y[5];
        int tmp = u;
        for (int i = 4; i >= 0; i--) { y[i] = tmp % 7; tmp /= 7; }
        out << c << " " << y[0] << " " << y[1] << " " << y[2] << " " << y[3] << " " << y[4] << "\n";
    }
}

int main(int argc, char** argv) {
    string seed_path = (argc > 1) ? argv[1] : "seed_12143_c5.txt";
    string out_path = (argc > 2) ? argv[2] : "best_c5_lift.txt";
    uint64_t rng_seed = (argc > 3) ? stoull(argv[3]) : 20261220ULL;
    int w_steps = (argc > 4) ? stoi(argv[4]) : 800000;
    int rounds = (argc > 5) ? stoi(argv[5]) : 4;

    C7p g3, g5;
    g3.init(3);
    g5.init(5);

    State S, W;
    S.init(&g3, S_CONF);
    W.init(&g5, W_CONF);

    ifstream in(seed_path);
    if (!in) { cerr << "Cannot open " << seed_path << "\n"; return 1; }
    string tag;
    int ns, nw;
    in >> tag >> ns;
    for (int i = 0; i < ns; i++) {
        int x0, x1, x2, c;
        in >> x0 >> x1 >> x2 >> c;
        S.add(c, x0 * 49 + x1 * 7 + x2);
    }
    in >> tag >> nw;
    for (int i = 0; i < nw; i++) {
        int c, y0, y1, y2, y3, y4;
        in >> c >> y0 >> y1 >> y2 >> y3 >> y4;
        W.add(c, y0 * 2401 + y1 * 343 + y2 * 49 + y3 * 7 + y4);
    }

    cout << "Loaded S=" << S.list_v.size() << " ok=" << S.verify()
         << " sz=[" << S.color_sz[0] << "," << S.color_sz[1] << "," << S.color_sz[2] << "," << S.color_sz[3] << "," << S.color_sz[4] << "]\n";
    cout << "Loaded W=" << W.list_v.size() << " ok=" << W.verify()
         << " sz=[" << W.color_sz[0] << "," << W.color_sz[1] << "," << W.color_sz[2] << "," << W.color_sz[3] << "," << W.color_sz[4] << "]\n";

    array<long long, 5> sw{}, ww{};
    for (int c = 0; c < 5; c++) { sw[c] = S.color_sz[c]; ww[c] = W.color_sz[c]; }
    long long global_best = W.score(sw);
    cout << "Initial score = " << global_best << "\n" << flush;

    vector<int> best_S = S.list_v, best_W = W.list_v;
    array<int, 5> best_Ssz = S.color_sz, best_Wsz = W.color_sz;

    mt19937_64 rng(rng_seed);

    for (int rnd = 0; rnd < rounds; rnd++) {
        cout << "\n--- Round " << rnd << " ---\n" << flush;
        // Phase A: Optimize W given current S weights (with 2 sub-runs: one warm from current, one reheated)
        for (int c = 0; c < 5; c++) sw[c] = S.color_sz[c];
        vector<int> tmp_W;
        array<int, 5> tmp_Wsz;
        double T0 = (rnd % 2 == 0) ? 35.0 : 90.0;
        long long scW = optimize_state(W, sw, w_steps, T0, 0.8, rng, tmp_W, tmp_Wsz, true, "W");
        // Restore best W
        W.init(&g5, W_CONF);
        for (int idx : tmp_W) W.add(idx / N5, idx % N5);
        cout << "  After W: score=" << scW << " ok=" << W.verify()
             << " W_sz=[" << W.color_sz[0] << "," << W.color_sz[1] << "," << W.color_sz[2] << "," << W.color_sz[3] << "," << W.color_sz[4] << "]\n" << flush;
        if (scW > global_best) {
            global_best = scW;
            best_S = S.list_v; best_W = W.list_v;
            best_Ssz = S.color_sz; best_Wsz = W.color_sz;
            save_solution(out_path, best_S, best_W);
        }

        // Phase B: Optimize S given current W weights (both warm start and random restarts!)
        for (int c = 0; c < 5; c++) ww[c] = W.color_sz[c];
        vector<int> tmp_S = S.list_v;
        array<int, 5> tmp_Ssz = S.color_sz;
        long long best_scS = S.score(ww);
        {
            vector<int> cand_S;
            array<int, 5> cand_Ssz;
            long long scS = optimize_state(S, ww, 250000, 120.0, 1.0, rng, cand_S, cand_Ssz, true, "S-warm");
            if (scS > best_scS) { best_scS = scS; tmp_S = cand_S; tmp_Ssz = cand_Ssz; }
        }
        for (int rs = 0; rs < 6; rs++) {
            State Sr;
            Sr.init(&g3, S_CONF);
            Sr.full_fill(ww, rng);
            vector<int> cand_S;
            array<int, 5> cand_Ssz;
            long long scS = optimize_state(Sr, ww, 200000, 200.0, 1.0, rng, cand_S, cand_Ssz, true, "S-rand");
            if (scS > best_scS) { best_scS = scS; tmp_S = cand_S; tmp_Ssz = cand_Ssz; }
        }
        S.init(&g3, S_CONF);
        for (int idx : tmp_S) S.add(idx / N3, idx % N3);
        cout << "  After S: score=" << best_scS << " ok=" << S.verify()
             << " S_sz=[" << S.color_sz[0] << "," << S.color_sz[1] << "," << S.color_sz[2] << "," << S.color_sz[3] << "," << S.color_sz[4] << "]\n" << flush;
        if (best_scS > global_best) {
            global_best = best_scS;
            best_S = S.list_v; best_W = W.list_v;
            best_Ssz = S.color_sz; best_Wsz = W.color_sz;
            save_solution(out_path, best_S, best_W);
        }
    }

    cout << "\n=== GLOBAL BEST SCORE = " << global_best << " ===\n";
    cout << "  S_sz=[" << best_Ssz[0] << "," << best_Ssz[1] << "," << best_Ssz[2] << "," << best_Ssz[3] << "," << best_Ssz[4] << "] (sum="
         << (best_Ssz[0]+best_Ssz[1]+best_Ssz[2]+best_Ssz[3]+best_Ssz[4]) << ")\n";
    cout << "  W_sz=[" << best_Wsz[0] << "," << best_Wsz[1] << "," << best_Wsz[2] << "," << best_Wsz[3] << "," << best_Wsz[4] << "] (sum="
         << (best_Wsz[0]+best_Wsz[1]+best_Wsz[2]+best_Wsz[3]+best_Wsz[4]) << ")\n";
    save_solution(out_path, best_S, best_W);
    return 0;
}
