// Ultra-fast dedicated W optimizer in C_5 \boxtimes C_7^5 for a FIXED balanced S catalyst
// (e.g. best_S_K5_12511: S=[9,16,18,17,10], where W=[k,367-k,k,367-k,k] scores 12111 + 4*k!).
// Supports init modes:
//   "twin0"   : W1 = seed_d5_367, W3 = seed_d5_367 (init score = 12111!)
//   "twin_sh" : W1 = seed_d5_367, W3 = seed_d5_367 + (6,0,5,1,0)
//   "w12143"  : W  = 12143's W=[26,341,8,359,8]
//   "rand"    : balanced random greedy init
//   "rand_alt": W1, W3 first, then W0, W2, W4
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
static constexpr int P5[5] = {2401, 343, 49, 7, 1};
// W_CONF = C_5: c conflicts with c, c+1, c+4 (so W1 and W3 DO NOT conflict!)
static constexpr int W_CONF[5][3] = {
    {0, 1, 4}, {1, 2, 0}, {2, 3, 1}, {3, 4, 2}, {4, 0, 3}
};

struct WState {
    vector<vector<int>> nbrs; // 243 closed nbrs in Z_7^5
    vector<uint8_t> in_set;   // 5 * N5
    vector<uint16_t> c_cnt;   // 5 * N5
    vector<int> list_v, pos_v;
    array<int, 5> csz{};

    void init_graph() {
        nbrs.assign(N5, {});
        for (int u = 0; u < N5; u++) {
            int c[5], tmp = u;
            for (int i = 4; i >= 0; i--) { c[i] = tmp % 7; tmp /= 7; }
            nbrs[u].reserve(243);
            for (int m = 0; m < 243; m++) {
                int tm = m, v = 0;
                for (int i = 4; i >= 0; i--) {
                    int s = (tm % 3) - 1; tm /= 3;
                    int nc = c[i] + s;
                    if (nc < 0) nc += 7; else if (nc >= 7) nc -= 7;
                    v += nc * P5[i];
                }
                nbrs[u].push_back(v);
            }
        }
        in_set.assign(5 * N5, 0);
        c_cnt.assign(5 * N5, 0);
        pos_v.assign(5 * N5, -1);
        list_v.clear();
        csz = {0, 0, 0, 0, 0};
    }

    inline bool is_free(int c, int u) const {
        if (in_set[c * N5 + u]) return false;
        return c_cnt[W_CONF[c][0] * N5 + u] == 0
            && c_cnt[W_CONF[c][1] * N5 + u] == 0
            && c_cnt[W_CONF[c][2] * N5 + u] == 0;
    }
    inline void add(int c, int u) {
        int idx = c * N5 + u;
        in_set[idx] = 1; pos_v[idx] = (int)list_v.size(); list_v.push_back(idx);
        csz[c]++;
        int base = c * N5;
        for (int v : nbrs[u]) c_cnt[base + v]++;
    }
    inline void rem(int c, int u) {
        int idx = c * N5 + u;
        in_set[idx] = 0;
        int p = pos_v[idx], last = list_v.back();
        list_v[p] = last; pos_v[last] = p; list_v.pop_back(); pos_v[idx] = -1;
        csz[c]--;
        int base = c * N5;
        for (int v : nbrs[u]) c_cnt[base + v]--;
    }
    long long score(const array<long long, 5>& w) const {
        long long s = 0;
        for (int c = 0; c < 5; c++) s += w[c] * csz[c];
        return s;
    }
    bool verify() const {
        for (int idx : list_v) {
            int c = idx / N5, u = idx % N5;
            for (int k = 0; k < 3; k++) {
                int cc = W_CONF[c][k];
                if (c_cnt[cc * N5 + u] != (cc == c ? 1 : 0)) return false;
            }
        }
        return true;
    }
    void greedy_fill_from(const vector<int>& removed, const array<long long, 5>& w, mt19937_64& rng) {
        static thread_local vector<uint32_t> seen(5 * N5, 0);
        static thread_local uint32_t stamp = 0;
        stamp++;
        if (stamp == 0) { fill(seen.begin(), seen.end(), 0); stamp = 1; }
        vector<int> cands;
        cands.reserve(512);
        for (int ridx : removed) {
            int rc = ridx / N5, ru = ridx % N5;
            for (int k = 0; k < 3; k++) {
                int cc = W_CONF[rc][k];
                int base = cc * N5;
                for (int v : nbrs[ru]) {
                    int cand = base + v;
                    if (seen[cand] != stamp && is_free(cc, v)) { seen[cand] = stamp; cands.push_back(cand); }
                }
            }
        }
        if (cands.size() > 1) {
            shuffle(cands.begin(), cands.end(), rng);
            sort(cands.begin(), cands.end(), [&](int a, int b) { return w[a / N5] > w[b / N5]; });
        }
        for (int cand : cands) if (is_free(cand / N5, cand % N5)) add(cand / N5, cand % N5);
    }
};

static vector<int> load_5d(const string& path, array<int, 5> sh = {0,0,0,0,0}) {
    vector<int> out;
    ifstream in(path);
    string line;
    while (getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        istringstream iss(line);
        int a[5];
        for (int i = 0; i < 5; i++) iss >> a[i];
        int u = 0;
        for (int i = 0; i < 5; i++) u += ((a[i] + sh[i]) % 7) * P5[i];
        out.push_back(u);
    }
    return out;
}

static void save_lift(const string& path, const vector<pair<int,int>>& S_pts, const vector<int>& W_list) {
    ofstream out(path);
    out << "# d=8 C5 catalyst lift W_sum=" << W_list.size() << " S_sum=" << S_pts.size() << "\n";
    array<vector<int>, 5> sb, wb;
    for (auto& [u, c] : S_pts) sb[c].push_back(u);
    for (int idx : W_list) wb[idx / N5].push_back(idx % N5);
    for (int c = 0; c < 5; c++) {
        for (int u : sb[c]) {
            int x0 = u / 49, x1 = (u / 7) % 7, x2 = u % 7;
            for (int v : wb[c]) {
                int y[5], tmp = v;
                for (int i = 4; i >= 0; i--) { y[i] = tmp % 7; tmp /= 7; }
                out << x0 << " " << x1 << " " << x2 << " "
                    << y[0] << " " << y[1] << " " << y[2] << " " << y[3] << " " << y[4] << "\n";
            }
        }
    }
}

int main(int argc, char** argv) {
    // Args: S_file mode d5_seed_file w12143_file out_lift steps rng_seed T0 T1
    string s_file = argv[1];
    string mode = argv[2];
    string d5_file = argv[3];
    string w12143_file = argv[4];
    string out_lift = argv[5];
    int steps = stoi(argv[6]);
    uint64_t rng_seed = stoull(argv[7]);
    double T0 = stod(argv[8]);
    double T1 = stod(argv[9]);

    // Load S
    vector<pair<int,int>> S_pts;
    array<long long, 5> w{};
    {
        ifstream in(s_file);
        string line;
        while (getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            istringstream iss(line);
            int x0, x1, x2, c;
            iss >> x0 >> x1 >> x2 >> c;
            S_pts.emplace_back(x0 * 49 + x1 * 7 + x2, c);
            w[c]++;
        }
    }
    cout << "S loaded (" << S_pts.size() << "): w=[" << w[0] << "," << w[1] << "," << w[2] << "," << w[3] << "," << w[4] << "] mode=" << mode << "\n" << flush;

    WState st;
    st.init_graph();
    mt19937_64 rng(rng_seed);
    uniform_real_distribution<double> u01(0.0, 1.0);

    if (mode == "twin0") {
        auto A = load_5d(d5_file);
        for (int u : A) { st.add(1, u); st.add(3, u); }
    } else if (mode == "twin_sh") {
        auto A = load_5d(d5_file);
        auto B = load_5d(d5_file, {6, 0, 5, 1, 0});
        for (int u : A) if (st.is_free(1, u)) st.add(1, u);
        for (int u : B) if (st.is_free(3, u)) st.add(3, u);
        // Greedy fill remaining
        for (int c : {0, 2, 4, 1, 3})
            for (int u = 0; u < N5; u++) if (st.is_free(c, u)) st.add(c, u);
    } else if (mode == "w12143") {
        ifstream in(w12143_file);
        string tag; int ns, nw;
        in >> tag >> ns;
        for (int i = 0; i < ns; i++) { int a,b,c,d; in >> a >> b >> c >> d; }
        in >> tag >> nw;
        for (int i = 0; i < nw; i++) {
            int c, y0, y1, y2, y3, y4;
            in >> c >> y0 >> y1 >> y2 >> y3 >> y4;
            st.add(c, y0*P5[0] + y1*P5[1] + y2*P5[2] + y3*P5[3] + y4);
        }
    } else if (mode == "unweighted_rand") {
        w = {1, 1, 1, 1, 1};
        vector<int> perm(5 * N5);
        iota(perm.begin(), perm.end(), 0);
        shuffle(perm.begin(), perm.end(), rng);
        for (int idx : perm) if (st.is_free(idx / N5, idx % N5)) st.add(idx / N5, idx % N5);
    } else {
        // rand
        vector<int> perm(5 * N5);
        iota(perm.begin(), perm.end(), 0);
        shuffle(perm.begin(), perm.end(), rng);
        for (int idx : perm) if (st.is_free(idx / N5, idx % N5)) st.add(idx / N5, idx % N5);
    }

    long long cur = st.score(w), best = cur;
    vector<int> best_list = st.list_v;
    array<int, 5> best_sz = st.csz;
    cout << "INIT score=" << cur << " ok=" << st.verify() << " sum=" << st.list_v.size()
         << " sz=[" << st.csz[0] << "," << st.csz[1] << "," << st.csz[2] << "," << st.csz[3] << "," << st.csz[4] << "]\n" << flush;

    vector<int> confs;
    confs.reserve(32);

    // For balanced S=[9,16,18,17,10], every color matters — sample uniformly!
    for (int step = 0; step < steps; step++) {
        double frac = (double)step / max(1, steps - 1);
        double T = T0 * pow(T1 / T0, frac);

        int c = (int)(rng() % 5);
        int u = (int)(rng() % N5);
        if (st.in_set[c * N5 + u]) continue;

        confs.clear();
        for (int k = 0; k < 3; k++) {
            int cc = W_CONF[c][k];
            int base = cc * N5;
            if (st.c_cnt[base + u] == 0) continue;
            for (int v : st.nbrs[u]) if (st.in_set[base + v]) confs.push_back(base + v);
        }
        if (confs.size() > 4 && u01(rng) > 0.08) continue;

        long long prev = cur;
        for (int ridx : confs) st.rem(ridx / N5, ridx % N5);
        st.add(c, u);
        size_t mark = st.list_v.size();
        st.greedy_fill_from(confs, w, rng);
        long long nxt = st.score(w);
        long long delta = nxt - prev;

        if (delta >= 0 || u01(rng) < exp((double)delta / T)) {
            cur = nxt;
            if (cur > best) {
                best = cur;
                best_list = st.list_v;
                best_sz = st.csz;
                cout << "  [step=" << step << " T=" << T << "] BEST=" << best << " sum=" << best_list.size()
                     << " sz=[" << best_sz[0] << "," << best_sz[1] << "," << best_sz[2] << "," << best_sz[3] << "," << best_sz[4] << "]\n" << flush;
                if (best >= 12144 && mode != "unweighted_rand") {
                    save_lift(out_lift, S_pts, best_list);
                }
            }
        } else {
            while (st.list_v.size() > mark) { int aidx = st.list_v.back(); st.rem(aidx / N5, aidx % N5); }
            st.rem(c, u);
            for (int ridx : confs) st.add(ridx / N5, ridx % N5);
        }
        if (step > 0 && step % 100000 == 0) {
            cout << "  [prog step=" << step << " cur=" << cur << " best=" << best << " sz=["
                 << st.csz[0] << "," << st.csz[1] << "," << st.csz[2] << "," << st.csz[3] << "," << st.csz[4] << "]]\n" << flush;
        }
    }
    cout << "DONE. BEST=" << best << " ok=" << st.verify() << " sum=" << best_list.size()
         << " sz=[" << best_sz[0] << "," << best_sz[1] << "," << best_sz[2] << "," << best_sz[3] << "," << best_sz[4] << "]\n" << flush;
    return 0;
}
