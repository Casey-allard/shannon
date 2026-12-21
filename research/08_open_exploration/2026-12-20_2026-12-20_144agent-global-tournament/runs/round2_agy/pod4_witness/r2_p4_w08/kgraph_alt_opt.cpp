// Generalized K-color catalyst alternating SA optimizer for C_7^a \boxtimes C_7^b (a+b=8).
// Enforces H_S u H_W = K_K so the lifted set {(x,y): exists c, (x,c) in S and (c,y) in W}
// is GUARANTEED independent in C_7^8, with an exact C_7^8 conflict check before saving.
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

static inline int lee7(int a, int b) {
    int d = a > b ? a - b : b - a;
    return d <= 3 ? d : 7 - d;
}

static inline int cyc_dist(int a, int b, int n) {
    int d = a > b ? a - b : b - a;
    return d <= n - d ? d : n - d;
}

struct C7p {
    int d, n;
    vector<int> p7;
    vector<vector<int>> nbrs;
    void init(int d_) {
        d = d_;
        n = 1;
        for (int i = 0; i < d; i++) n *= 7;
        p7.assign(d, 1);
        for (int i = d - 2; i >= 0; i--) p7[i] = p7[i + 1] * 7;
        nbrs.assign(n, {});
        vector<int> coords(d);
        int sz = 1;
        for (int i = 0; i < d; i++) sz *= 3;
        for (int u = 0; u < n; u++) {
            int x = u;
            for (int i = d - 1; i >= 0; i--) { coords[i] = x % 7; x /= 7; }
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
    int encode(const vector<int>& c) const {
        int u = 0;
        for (int i = 0; i < d; i++) u += c[i] * p7[i];
        return u;
    }
    vector<int> decode(int u) const {
        vector<int> c(d);
        for (int i = d - 1; i >= 0; i--) { c[i] = u % 7; u /= 7; }
        return c;
    }
};

struct State {
    const C7p* g;
    int K;
    vector<vector<int>> conf; // conf[c] includes c itself + conflicting colors
    vector<uint8_t> in_set;
    vector<uint16_t> c_cnt;
    vector<int> list_v, pos_v;
    vector<int> color_sz;

    void init(const C7p* g_, const vector<vector<int>>& conf_) {
        g = g_;
        conf = conf_;
        K = (int)conf.size();
        int tot = K * g->n;
        in_set.assign(tot, 0);
        c_cnt.assign(tot, 0);
        pos_v.assign(tot, -1);
        list_v.clear();
        color_sz.assign(K, 0);
    }

    inline bool is_free(int c, int u) const {
        int n = g->n;
        if (in_set[c * n + u]) return false;
        for (int cc : conf[c]) {
            if (c_cnt[cc * n + u] != 0) return false;
        }
        return true;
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

    long long score(const vector<long long>& w) const {
        long long s = 0;
        for (int c = 0; c < K; c++) s += w[c] * color_sz[c];
        return s;
    }

    bool verify() const {
        int n = g->n;
        for (int idx : list_v) {
            int c = idx / n, u = idx % n;
            for (int cc : conf[c]) {
                int exp_cnt = (cc == c) ? 1 : 0;
                if (c_cnt[cc * n + u] != exp_cnt) return false;
            }
        }
        return true;
    }

    inline void get_conflicts(int c, int u, vector<int>& out) const {
        out.clear();
        int n = g->n;
        for (int cc : conf[c]) {
            int base = cc * n;
            if (c_cnt[base + u] == 0) continue;
            for (int v : g->nbrs[u]) {
                if (in_set[base + v]) out.push_back(base + v);
            }
        }
    }

    void greedy_fill_from(const vector<int>& removed, const vector<long long>& w, mt19937_64& rng) {
        int n = g->n;
        static thread_local vector<uint32_t> seen;
        static thread_local uint32_t stamp = 0;
        if ((int)seen.size() < K * n) seen.assign(K * n, 0);
        stamp++;
        if (stamp == 0) { fill(seen.begin(), seen.end(), 0); stamp = 1; }

        vector<int> cands;
        cands.reserve(512);
        for (int ridx : removed) {
            int rc = ridx / n, ru = ridx % n;
            for (int cc : conf[rc]) {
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
        shuffle(cands.begin(), cands.end(), rng);
        sort(cands.begin(), cands.end(), [&](int a, int b) { return w[a / n] > w[b / n]; });
        for (int cand : cands) {
            int c = cand / n, u = cand % n;
            if (is_free(c, u)) add(c, u);
        }
    }

    void full_fill(const vector<long long>& w, mt19937_64& rng) {
        int n = g->n;
        vector<int> corder(K);
        iota(corder.begin(), corder.end(), 0);
        shuffle(corder.begin(), corder.end(), rng);
        stable_sort(corder.begin(), corder.end(), [&](int a, int b) { return w[a] > w[b]; });
        vector<int> perm(n);
        iota(perm.begin(), perm.end(), 0);
        for (int c : corder) {
            if (w[c] <= 0) continue;
            shuffle(perm.begin(), perm.end(), rng);
            for (int u : perm) if (is_free(c, u)) add(c, u);
        }
    }
};

static long long optimize_state(State& st, const vector<long long>& w, int steps, double T0, double T1,
                                mt19937_64& rng, vector<int>& best_list, vector<int>& best_csz,
                                bool verbose = false, const string& tag = "") {
    int n = st.g->n, K = st.K;
    uniform_real_distribution<double> u01(0.0, 1.0);
    long long cur = st.score(w), best = cur;
    best_list = st.list_v;
    best_csz = st.color_sz;

    double tot_p = 0;
    vector<double> cdf(K, 0.0);
    for (int c = 0; c < K; c++) {
        double p = (w[c] > 0) ? (1.0 + 0.05 * w[c]) : 0.0;
        tot_p += p;
        cdf[c] = tot_p;
    }
    if (tot_p == 0) return best;

    vector<int> confs, removed;
    confs.reserve(64);
    removed.reserve(64);

    for (int step = 0; step < steps; step++) {
        double frac = (double)step / max(1, steps - 1);
        double T = T0 * pow(T1 / T0, frac);

        int roll = (int)(rng() % 100);
        if (roll < 88) {
            double r = u01(rng) * tot_p;
            int c = 0;
            while (c < K - 1 && r > cdf[c]) c++;
            int u = (int)(rng() % n);
            if (st.in_set[c * n + u]) continue;
            st.get_conflicts(c, u, confs);
            if ((int)confs.size() > 6 && u01(rng) > 0.08) continue;

            long long prev = cur;
            removed = confs;
            for (int ridx : removed) st.rem(ridx / n, ridx % n);
            st.add(c, u);
            size_t mark = st.list_v.size();
            st.greedy_fill_from(removed, w, rng);
            long long nxt = st.score(w);
            long long delta = nxt - prev;
            if (delta >= 0 || u01(rng) < exp((double)delta / T)) {
                cur = nxt;
                if (cur > best) {
                    best = cur;
                    best_list = st.list_v;
                    best_csz = st.color_sz;
                    if (verbose) {
                        cout << "  [" << tag << " step=" << step << "] BEST=" << best << " sz=[";
                        for (int i = 0; i < K; i++) cout << (i ? "," : "") << best_csz[i];
                        cout << "]\n" << flush;
                    }
                }
            } else {
                while (st.list_v.size() > mark) {
                    int aidx = st.list_v.back();
                    st.rem(aidx / n, aidx % n);
                }
                st.rem(c, u);
                for (int ridx : removed) st.add(ridx / n, ridx % n);
            }
        } else {
            if (st.list_v.empty()) continue;
            int sidx = st.list_v[rng() % st.list_v.size()];
            int sc = sidx / n, su = sidx % n;
            removed.clear();
            for (int cc : st.conf[sc]) {
                int base = cc * n;
                for (int v : st.g->nbrs[su]) {
                    if (st.in_set[base + v]) removed.push_back(base + v);
                }
            }
            if (removed.size() > 10) continue;
            long long prev = cur;
            for (int ridx : removed) st.rem(ridx / n, ridx % n);
            size_t mark = st.list_v.size();
            st.greedy_fill_from(removed, w, rng);
            long long nxt = st.score(w);
            long long delta = nxt - prev;
            if (delta >= 0 || u01(rng) < exp((double)delta / (T * 1.5))) {
                cur = nxt;
                if (cur > best) {
                    best = cur;
                    best_list = st.list_v;
                    best_csz = st.color_sz;
                    if (verbose) {
                        cout << "  [" << tag << " KICK step=" << step << "] BEST=" << best << " sz=[";
                        for (int i = 0; i < K; i++) cout << (i ? "," : "") << best_csz[i];
                        cout << "]\n" << flush;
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

static void make_complement_pair(const string& hname, vector<vector<int>>& confS, vector<vector<int>>& confW) {
    int K = 0;
    if (hname == "C5") K = 5;
    else if (hname == "C7" || hname == "Cbar7") K = 7;
    else if (hname == "C9" || hname == "Cbar9") K = 9;
    else if (hname == "C11") K = 11;
    confS.assign(K, {});
    confW.assign(K, {});
    bool w_is_cycle = (hname == "C5" || hname == "C7" || hname == "C9" || hname == "C11");
    for (int i = 0; i < K; i++) {
        for (int j = 0; j < K; j++) {
            int cd = cyc_dist(i, j, K);
            if (w_is_cycle) {
                if (cd <= 1) confW[i].push_back(j);
                if (i == j || cd >= 2) confS[i].push_back(j);
            } else {
                if (cd <= 1) confS[i].push_back(j);
                if (i == j || cd >= 2) confW[i].push_back(j);
            }
        }
    }
}

static void save_lift(const string& path, const C7p& gS, const C7p& gW, int K,
                      const vector<int>& S_list, const vector<int>& W_list) {
    ofstream out(path);
    out << "# d=8 catalyst lift a=" << gS.d << " b=" << gW.d << " K=" << K << "\n";
    vector<vector<int>> sb(K), wb(K);
    for (int idx : S_list) sb[idx / gS.n].push_back(idx % gS.n);
    for (int idx : W_list) wb[idx / gW.n].push_back(idx % gW.n);
    for (int c = 0; c < K; c++) {
        for (int u : sb[c]) {
            auto sc = gS.decode(u);
            for (int v : wb[c]) {
                auto wc = gW.decode(v);
                for (int i = 0; i < gS.d; i++) out << sc[i] << " ";
                for (int i = 0; i < gW.d; i++) out << wc[i] << (i + 1 == gW.d ? "\n" : " ");
            }
        }
    }
}

int main(int argc, char** argv) {
    // Args: a b hname out_path seed rounds w_steps [w_seed_file] [s_seed_file]
    if (argc < 8) {
        cerr << "Usage: kgraph_alt_opt a b hname out_path seed rounds w_steps [w_seed_file] [s_seed_file]\n";
        return 1;
    }
    int a = stoi(argv[1]), b = stoi(argv[2]);
    string hname = argv[3], out_path = argv[4];
    uint64_t rng_seed = stoull(argv[5]);
    int rounds = stoi(argv[6]), w_steps = stoi(argv[7]);
    string w_seed_file = (argc > 8) ? argv[8] : "";
    string s_seed_file = (argc > 9) ? argv[9] : "";

    vector<vector<int>> confS, confW;
    make_complement_pair(hname, confS, confW);
    int K = (int)confS.size();

    C7p gS, gW;
    gS.init(a);
    gW.init(b);

    State S, W;
    S.init(&gS, confS);
    W.init(&gW, confW);

    mt19937_64 rng(rng_seed);

    // Optional seed loading: format is plain coords in Z_7^(a+b), split as [0..a-1] and [a..a+b-1]
    // For w_seed_file: coords of Z_7^(1+b) where coord 0 is c in 0..K-1, or last coord is c!
    if (!w_seed_file.empty()) {
        // Parse "col_idx file_path" or just file_path (default last coord)
        int col = b;
        string fp = w_seed_file;
        size_t sep = w_seed_file.find(':');
        if (sep != string::npos) {
            col = stoi(w_seed_file.substr(0, sep));
            fp = w_seed_file.substr(sep + 1);
        }
        ifstream in(fp);
        string line;
        while (getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            istringstream iss(line);
            vector<int> row;
            int x;
            while (iss >> x) row.push_back(x);
            if ((int)row.size() != b + 1) continue;
            int c = row[col];
            vector<int> wc;
            for (int i = 0; i < b + 1; i++) if (i != col) wc.push_back(row[i]);
            int u = gW.encode(wc);
            if (W.is_free(c, u)) W.add(c, u);
        }
    } else {
        vector<long long> uw(K, 1);
        W.full_fill(uw, rng);
    }

    if (!s_seed_file.empty()) {
        int col = a;
        string fp = s_seed_file;
        size_t sep = s_seed_file.find(':');
        if (sep != string::npos) {
            col = stoi(s_seed_file.substr(0, sep));
            fp = s_seed_file.substr(sep + 1);
        }
        ifstream in(fp);
        string line;
        while (getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            istringstream iss(line);
            vector<int> row;
            int x;
            while (iss >> x) row.push_back(x);
            if ((int)row.size() != a + 1) continue;
            int c = row[col];
            vector<int> sc;
            for (int i = 0; i < a + 1; i++) if (i != col) sc.push_back(row[i]);
            int u = gS.encode(sc);
            if (S.is_free(c, u)) S.add(c, u);
        }
    } else {
        // Initialize S weighted by W
        vector<long long> ww(K);
        for (int c = 0; c < K; c++) ww[c] = W.color_sz[c];
        S.full_fill(ww, rng);
    }

    cout << "Config: a=" << a << " b=" << b << " H=" << hname << " K=" << K << "\n";
    cout << "Init W ok=" << W.verify() << " sum=" << W.list_v.size() << " sz=[";
    for (int c = 0; c < K; c++) cout << (c ? "," : "") << W.color_sz[c];
    cout << "]\n";
    cout << "Init S ok=" << S.verify() << " sum=" << S.list_v.size() << " sz=[";
    for (int c = 0; c < K; c++) cout << (c ? "," : "") << S.color_sz[c];
    cout << "]\n" << flush;

    vector<long long> sw(K), ww(K);
    for (int c = 0; c < K; c++) { sw[c] = S.color_sz[c]; ww[c] = W.color_sz[c]; }
    long long global_best = W.score(sw);
    vector<int> best_S = S.list_v, best_W = W.list_v;
    vector<int> best_Ssz = S.color_sz, best_Wsz = W.color_sz;
    cout << "Init score=" << global_best << "\n" << flush;

    for (int rnd = 0; rnd < rounds; rnd++) {
        cout << "\n--- Round " << rnd << " ---\n" << flush;
        // Phase S (if a <= b, optimize S with warm + restarts first!)
        for (int c = 0; c < K; c++) ww[c] = W.color_sz[c];
        vector<int> tmp_S = S.list_v, tmp_Ssz = S.color_sz;
        long long best_scS = S.score(ww);
        int s_steps = (a <= 3) ? 200000 : w_steps;
        {
            vector<int> cand, csz;
            long long sc = optimize_state(S, ww, s_steps, 40.0 + 40.0 * (rnd % 2), 0.5, rng, cand, csz, true, "S-w");
            if (sc > best_scS) { best_scS = sc; tmp_S = cand; tmp_Ssz = csz; }
        }
        int s_restarts = (a <= 3) ? 6 : 1;
        for (int rs = 0; rs < s_restarts; rs++) {
            State Sr; Sr.init(&gS, confS);
            Sr.full_fill(ww, rng);
            vector<int> cand, csz;
            long long sc = optimize_state(Sr, ww, s_steps, 120.0, 0.8, rng, cand, csz, true, "S-r");
            if (sc > best_scS) { best_scS = sc; tmp_S = cand; tmp_Ssz = csz; }
        }
        S.init(&gS, confS);
        for (int idx : tmp_S) S.add(idx / gS.n, idx % gS.n);
        cout << "  After S: score=" << best_scS << " ok=" << S.verify() << " sz=[";
        for (int c = 0; c < K; c++) cout << (c ? "," : "") << S.color_sz[c];
        cout << "]\n" << flush;
        if (best_scS > global_best) {
            global_best = best_scS; best_S = S.list_v; best_W = W.list_v;
            best_Ssz = S.color_sz; best_Wsz = W.color_sz;
            if (global_best >= 12144) save_lift(out_path, gS, gW, K, best_S, best_W);
        }

        // Phase W
        for (int c = 0; c < K; c++) sw[c] = S.color_sz[c];
        vector<int> tmp_W, tmp_Wsz;
        double T0 = (rnd % 2 == 0) ? 30.0 : 80.0;
        long long scW = optimize_state(W, sw, w_steps, T0, 0.5, rng, tmp_W, tmp_Wsz, true, "W-w");
        W.init(&gW, confW);
        for (int idx : tmp_W) W.add(idx / gW.n, idx % gW.n);
        cout << "  After W: score=" << scW << " ok=" << W.verify() << " sz=[";
        for (int c = 0; c < K; c++) cout << (c ? "," : "") << W.color_sz[c];
        cout << "]\n" << flush;
        if (scW > global_best) {
            global_best = scW; best_S = S.list_v; best_W = W.list_v;
            best_Ssz = S.color_sz; best_Wsz = W.color_sz;
            if (global_best >= 12144) save_lift(out_path, gS, gW, K, best_S, best_W);
        }
    }

    cout << "\n=== BEST SCORE = " << global_best << " ===\n";
    cout << "  S=["; for (int c = 0; c < K; c++) cout << (c ? "," : "") << best_Ssz[c]; cout << "] sum=" << best_S.size() << "\n";
    cout << "  W=["; for (int c = 0; c < K; c++) cout << (c ? "," : "") << best_Wsz[c]; cout << "] sum=" << best_W.size() << "\n";
    if (global_best >= 12144) {
        cout << "  SAVED TO " << out_path << "!\n";
    }
    return 0;
}
