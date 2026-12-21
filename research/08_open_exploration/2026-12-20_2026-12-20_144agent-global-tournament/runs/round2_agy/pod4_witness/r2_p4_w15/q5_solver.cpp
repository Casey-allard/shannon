// q5_solver.cpp — Ultra-fast exact/hybrid solver for Q_5(v_5) = C_7^5 / <v_5> (|Q|=2401)
// across all 6 valid full-support |H|=7 classes in Z_7^5.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static constexpr int N = 2401;  // 7^4
static constexpr int INV7[7] = {0, 1, 4, 5, 2, 3, 6};
static constexpr int POW7[5] = {1, 7, 49, 343, 2401};

inline int mod7(int x) { int r = x % 7; return r < 0 ? r + 7 : r; }

struct Graph {
    int deg;
    vector<int> adj;  // N * deg
    vector<int> offs;
    vector<int> fcs;
    int piv;
    array<int, 5> v;
};

Graph build_q5(const array<int, 5>& v) {
    Graph G;
    G.v = v;
    G.piv = 0;
    for (int j = 0; j < 5; ++j) if (mod7(v[j]) != 0) { G.piv = j; break; }
    int iv = INV7[mod7(v[G.piv])];
    int m[5];
    for (int j = 0; j < 5; ++j) m[j] = (mod7(v[j]) * iv) % 7;
    for (int j = 0; j < 5; ++j) if (j != G.piv) G.fcs.push_back(j);
    vector<uint8_t> seen(N, 0);
    for (int mask = 0; mask < 243; ++mask) {
        int t = mask, b[5]; bool nz = false;
        for (int j = 0; j < 5; ++j) { b[j] = (t % 3) - 1; t /= 3; if (b[j]) nz = true; }
        if (!nz) continue;
        int id = 0;
        for (int i = 0; i < 4; ++i) {
            int r = mod7(b[G.fcs[i]] - m[G.fcs[i]] * b[G.piv]);
            id += r * POW7[i];
        }
        if (id != 0 && !seen[id]) { seen[id] = 1; G.offs.push_back(id); }
    }
    sort(G.offs.begin(), G.offs.end());
    G.deg = (int)G.offs.size();
    G.adj.resize(N * G.deg);
    uint8_t c[N][4];
    for (int x = 0; x < N; ++x) {
        int t = x;
        for (int j = 0; j < 4; ++j) { c[x][j] = (uint8_t)(t % 7); t /= 7; }
    }
    for (int k = 0; k < G.deg; ++k) {
        int oc[4], t = G.offs[k];
        for (int j = 0; j < 4; ++j) { oc[j] = t % 7; t /= 7; }
        for (int u = 0; u < N; ++u) {
            int id = 0;
            for (int j = 0; j < 4; ++j) {
                int s = c[u][j] + oc[j]; if (s >= 7) s -= 7;
                id += s * POW7[j];
            }
            G.adj[u * G.deg + k] = id;
        }
    }
    return G;
}

int verify(const Graph& G, const vector<int>& s) {
    vector<uint8_t> in_s(N, 0);
    for (int u : s) { if (in_s[u]) return -1; in_s[u] = 1; }
    int conf = 0;
    for (int u : s) {
        const int* row = G.adj.data() + u * G.deg;
        for (int k = 0; k < G.deg; ++k) if (in_s[row[k]]) conf++;
    }
    return conf / 2;
}

vector<int> solve_q5(const Graph& G, double sec, uint64_t seed) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    vector<uint8_t> in_set(N, 0);
    vector<uint16_t> conf(N, 0);
    vector<int> cur, pos(N, -1), best_set;
    const int deg = G.deg;
    auto add_v = [&](int u) {
        in_set[u] = 1; pos[u] = (int)cur.size(); cur.push_back(u);
        const int* row = G.adj.data() + u * deg;
        for (int k = 0; k < deg; ++k) conf[row[k]]++;
    };
    auto rem_v = [&](int u) {
        in_set[u] = 0; int p = pos[u]; int last = cur.back();
        cur[p] = last; pos[last] = p; cur.pop_back(); pos[u] = -1;
        const int* row = G.adj.data() + u * deg;
        for (int k = 0; k < deg; ++k) conf[row[k]]--;
    };
    auto clear_all = [&]() {
        cur.clear(); fill(in_set.begin(), in_set.end(), 0);
        fill(conf.begin(), conf.end(), 0); fill(pos.begin(), pos.end(), -1);
    };
    vector<int> fl;
    auto greedy = [&]() {
        fl.clear();
        for (int x = 0; x < N; ++x) if (!in_set[x] && conf[x] == 0) fl.push_back(x);
        shuffle(fl.begin(), fl.end(), rng);
        for (int x : fl) if (!in_set[x] && conf[x] == 0) add_v(x);
    };
    for (int r = 0; r < 10; ++r) {
        clear_all(); add_v((int)(rng() % N)); greedy();
        if (cur.size() > best_set.size()) best_set = cur;
    }
    // K-fixed Min-Conflicts Tabu-SA climbing K = best+1, best+2, ...
    clear_all();
    for (int x : best_set) add_v(x);
    int64_t total_conf = 0;
    vector<int> tabu(N, -100000), cverts, bcands;
    auto add_one_min = [&]() {
        int best_v = -1, best_c = 10000;
        int st = (int)(rng() % N);
        for (int t = 0; t < N; ++t) {
            int z = st + t; if (z >= N) z -= N;
            if (!in_set[z] && conf[z] < best_c) {
                best_c = conf[z]; best_v = z;
                if (best_c == 0) break;
            }
        }
        total_conf += best_c;
        add_v(best_v);
    };
    add_one_min();
    auto t0 = chrono::steady_clock::now();
    int iter = 0, stag = 0, best_c_k = (int)total_conf;
    while (true) {
        iter++;
        if ((iter & 255) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= sec) break;
        if (total_conf == 0) {
            if (cur.size() > best_set.size()) best_set = cur;
            add_one_min();
            best_c_k = (int)total_conf;
            stag = 0;
            continue;
        }
        double T = 1.4 * pow(0.08 / 1.4, (double)(iter % 8000) / 8000.0);
        cverts.clear();
        for (int u : cur) if (conf[u] > 0) cverts.push_back(u);
        int u = cverts[rng() % cverts.size()];
        if (cverts.size() > 1 && (rng() & 1)) {
            int u2 = cverts[rng() % cverts.size()];
            if (conf[u2] > conf[u]) u = u2;
        }
        int old_cu = conf[u];
        rem_v(u); total_conf -= old_cu;
        int best_c = 10000; bcands.clear();
        for (int z = 0; z < N; ++z) {
            if (in_set[z] || z == u) continue;
            int cz = conf[z];
            if (cz > best_c) continue;
            if (iter - tabu[z] < 20 && cz > 0 && (total_conf + cz >= best_c_k)) continue;
            if (cz < best_c) { best_c = cz; bcands.clear(); bcands.push_back(z); }
            else if (bcands.size() < 32) bcands.push_back(z);
        }
        int v = bcands.empty() ? u : bcands[rng() % bcands.size()];
        int new_cv = (v == u) ? old_cu : (int)conf[v];
        if (v != u && (new_cv <= old_cu || u01(rng) < exp(-(double)(new_cv - old_cu) / T))) {
            add_v(v); total_conf += new_cv; tabu[u] = iter;
            if (total_conf < best_c_k) { best_c_k = (int)total_conf; stag = 0; }
            else stag++;
        } else {
            add_v(u); total_conf += old_cu; stag++;
        }
        if (stag >= 3000) {
            stag = 0;
            int tk = (int)best_set.size() + 1;
            if ((rng() % 3) == 0) {
                clear_all();
                for (int x : best_set) add_v(x);
                int kk = 4 + (int)(rng() % 10);
                for (int r = 0; r < kk && !cur.empty(); ++r) rem_v(cur[rng() % cur.size()]);
                greedy();
                total_conf = 0;
                for (int x : cur) total_conf += conf[x];
                total_conf /= 2;
                while ((int)cur.size() > tk) { int ru = cur[rng() % cur.size()]; total_conf -= conf[ru]; rem_v(ru); }
                while ((int)cur.size() < tk) add_one_min();
                best_c_k = (int)total_conf;
            } else {
                int kk = 2 + (int)(rng() % 4);
                for (int r = 0; r < kk; ++r) { int ru = cur[rng() % cur.size()]; total_conf -= conf[ru]; rem_v(ru); }
                for (int r = 0; r < kk; ++r) add_one_min();
            }
        }
    }
    return best_set;
}

int main(int argc, char** argv) {
    string outdir = (argc >= 2) ? argv[1] : ".";
    double sec = (argc >= 3) ? stod(argv[2]) : 8.0;
    vector<array<int, 5>> cls = {
        {2,3,3,3,3}, {2,2,3,3,3}, {2,2,2,3,3},
        {2,2,2,2,3}, {1,2,3,3,3}, {1,2,2,3,3}
    };
    vector<string> names = {"014", "023", "032", "041", "113", "122"};
    for (size_t i = 0; i < cls.size(); ++i) {
        auto G = build_q5(cls[i]);
        vector<thread> ths;
        vector<vector<int>> res(8);
        for (int t = 0; t < 8; ++t) {
            ths.emplace_back([&, t]() { res[t] = solve_q5(G, sec, 100001 + i * 997 + t * 131); });
        }
        for (auto& th : ths) th.join();
        vector<int> best;
        for (int t = 0; t < 8; ++t) if (res[t].size() > best.size()) best = res[t];
        int vc = verify(G, best);
        cout << "Q5 " << names[i] << " v=[";
        for (int j = 0; j < 5; ++j) cout << (j ? "," : "") << cls[i][j];
        cout << "] deg=" << G.deg << " K5=" << best.size() << " M5=" << (7 * best.size())
             << " M_lift_I3=" << (7 * best.size() * 33) << " conf=" << vc << endl;
        if (vc == 0) {
            ofstream f(outdir + "/q5_" + names[i] + "_K" + to_string(best.size()) + ".txt");
            f << "# v:"; for (int j = 0; j < 5; ++j) f << " " << cls[i][j]; f << "\n";
            f << "# fcs:"; for (int c : G.fcs) f << " " << c; f << "\n";
            for (int x : best) f << x << "\n";
        }
    }
    return 0;
}
