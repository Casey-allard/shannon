// q5_solver_v2.cpp — Super-charged Q_5(v_5) = C_7^5 / <v_5> (|Q|=2401) solver
// Combines:
//   - Multi-start greedy
//   - Dynamic vertex-weight (GLS/PCLS) K-fixed Min-Conflicts with exact full-N scan!
//   - 2-swap / ruin-and-recreate diversification
// Target: push K_5 from 49 (M_5=343, M_8=11,319) to 50..52 (M_5=350..364, M_8=11,550..12,012)!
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

static constexpr int N = 2401;
static constexpr int INV7[7] = {0, 1, 4, 5, 2, 3, 6};
static constexpr int POW7[5] = {1, 7, 49, 343, 2401};

inline int mod7(int x) { int r = x % 7; return r < 0 ? r + 7 : r; }

struct Graph {
    int deg;
    vector<int> adj;  // N * deg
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
    vector<int> offs;
    for (int mask = 0; mask < 243; ++mask) {
        int t = mask, b[5]; bool nz = false;
        for (int j = 0; j < 5; ++j) { b[j] = (t % 3) - 1; t /= 3; if (b[j]) nz = true; }
        if (!nz) continue;
        int id = 0;
        for (int i = 0; i < 4; ++i) {
            int r = mod7(b[G.fcs[i]] - m[G.fcs[i]] * b[G.piv]);
            id += r * POW7[i];
        }
        if (id != 0 && !seen[id]) { seen[id] = 1; offs.push_back(id); }
    }
    sort(offs.begin(), offs.end());
    G.deg = (int)offs.size();
    G.adj.resize(N * G.deg);
    uint8_t c[N][4];
    for (int x = 0; x < N; ++x) {
        int t = x;
        for (int j = 0; j < 4; ++j) { c[x][j] = (uint8_t)(t % 7); t /= 7; }
    }
    for (int k = 0; k < G.deg; ++k) {
        int oc[4], t = offs[k];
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

// Fast penalty-guided (GLS/NuMVC) K-fixed solver at exact target K!
vector<int> solve_q5_gls(const Graph& G, int target_k, const vector<int>* seed_set,
                         double sec, uint64_t seed) {
    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);
    const int deg = G.deg;
    vector<uint8_t> in_set(N, 0);
    vector<uint16_t> conf(N, 0);
    vector<int> pen(N, 1);         // vertex penalty (incremented when stuck in conflict!)
    vector<int> tabu(N, -100000);
    vector<int> cur, pos(N, -1), best_is;
    int64_t total_conf = 0;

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
        total_conf = 0;
    };
    auto add_min_conf = [&]() {
        int best_v = -1, best_c = 100000;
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
    auto init_random_greedy = [&]() {
        clear_all();
        vector<int> perm(N);
        iota(perm.begin(), perm.end(), 0);
        shuffle(perm.begin(), perm.end(), rng);
        for (int x : perm) if (conf[x] == 0) add_v(x);
        if (cur.size() > best_is.size()) best_is = cur;
        while ((int)cur.size() > target_k) {
            int u = cur[rng() % cur.size()];
            total_conf -= conf[u]; rem_v(u);
        }
        while ((int)cur.size() < target_k) add_min_conf();
    };

    if (seed_set && !seed_set->empty()) {
        clear_all();
        for (int x : *seed_set) add_v(x);
        best_is = cur;
        while ((int)cur.size() > target_k) {
            int u = cur[rng() % cur.size()];
            total_conf -= conf[u]; rem_v(u);
        }
        while ((int)cur.size() < target_k) add_min_conf();
    } else {
        init_random_greedy();
    }

    auto t0 = chrono::steady_clock::now();
    vector<int> cverts, bcands;
    int iter = 0, stag = 0, best_c = (int)total_conf;
    // Use bit-exact weighted scoring: score(v) = conf[v] * 16 + pen[v] - 1
    // Periodically smooth penalties
    int mode = (int)(seed % 3);  // 0=GLS-tabu, 1=pure SA, 2=GLS-aggressive
    while (true) {
        iter++;
        if ((iter & 255) == 0 && chrono::duration<double>(chrono::steady_clock::now() - t0).count() >= sec) break;
        if (total_conf == 0) {
            best_is = cur;
            target_k = (int)cur.size() + 1;
            add_min_conf();
            best_c = (int)total_conf;
            stag = 0;
            fill(pen.begin(), pen.end(), 1);
            continue;
        }
        cverts.clear();
        for (int u : cur) if (conf[u] > 0) cverts.push_back(u);
        if (cverts.empty()) { total_conf = 0; continue; }

        int u;
        if (mode == 1) {
            u = cverts[rng() % cverts.size()];
        } else {
            // Pick highest conf[u] + small noise
            u = cverts[rng() % cverts.size()];
            for (int r = 0; r < 2; ++r) {
                int u2 = cverts[rng() % cverts.size()];
                if (conf[u2] > conf[u] || (conf[u2] == conf[u] && pen[u2] > pen[u])) u = u2;
            }
        }
        int old_cu = conf[u];
        rem_v(u);
        total_conf -= old_cu;

        int min_sc = 1 << 30;
        bcands.clear();
        int tabu_len = (mode == 2) ? 14 : 22;
        if (mode == 1) {
            // Pure SA: pick minimum raw conf[z]
            for (int z = 0; z < N; ++z) {
                if (in_set[z] || z == u) continue;
                int cz = conf[z];
                if (cz > min_sc) continue;
                if (iter - tabu[z] < 12 && cz > 0 && (total_conf + cz >= best_c)) continue;
                if (cz < min_sc) { min_sc = cz; bcands.clear(); bcands.push_back(z); }
                else if (bcands.size() < 48) bcands.push_back(z);
            }
        } else {
            // GLS: pick minimum conf[z] + alpha*pen[z]
            for (int z = 0; z < N; ++z) {
                if (in_set[z] || z == u) continue;
                int cz = conf[z];
                int sc = (cz << 3) + pen[z];
                if (sc > min_sc) continue;
                if (iter - tabu[z] < tabu_len && cz > 0 && (total_conf + cz >= best_c)) continue;
                if (sc < min_sc) { min_sc = sc; bcands.clear(); bcands.push_back(z); }
                else if (bcands.size() < 48) bcands.push_back(z);
            }
        }
        int v = bcands.empty() ? u : bcands[rng() % bcands.size()];
        int new_cv = (v == u) ? old_cu : (int)conf[v];
        int delta = new_cv - old_cu;
        double T = (mode == 1) ? (1.2 * pow(0.05 / 1.2, (double)(iter % 10000) / 10000.0))
                               : (0.8 * pow(0.08 / 0.8, (double)(iter % 6000) / 6000.0));
        bool acc = (v != u) && (delta <= 0 || u01(rng) < exp(-(double)delta / T));
        if (acc) {
            add_v(v); total_conf += new_cv; tabu[u] = iter;
            if (total_conf < best_c) { best_c = (int)total_conf; stag = 0; }
            else {
                stag++;
                if (mode != 1 && (stag & 63) == 0) {
                    // Increment penalty on currently conflicting vertices!
                    for (int x : cur) if (conf[x] > 0) pen[x]++;
                }
            }
        } else {
            add_v(u); total_conf += old_cu; stag++;
            if (mode != 1) pen[u]++;
        }
        if ((iter & 8191) == 0 && mode != 1) {
            // Smooth penalties
            for (int x = 0; x < N; ++x) pen[x] = (pen[x] > 1) ? (pen[x] - pen[x] / 4) : 1;
        }
        if (stag >= 4500) {
            stag = 0;
            if ((rng() % 2) == 0) {
                init_random_greedy();
                best_c = (int)total_conf;
                fill(pen.begin(), pen.end(), 1);
            } else {
                int kk = 4 + (int)(rng() % 8);
                for (int r = 0; r < kk && !cur.empty(); ++r) {
                    int ru = cur[rng() % cur.size()];
                    total_conf -= conf[ru]; rem_v(ru);
                }
                for (int r = 0; r < kk; ++r) add_min_conf();
            }
        }
    }
    return best_is;
}

int main(int argc, char** argv) {
    string outdir = (argc >= 2) ? argv[1] : ".";
    double sec = (argc >= 3) ? stod(argv[2]) : 18.0;
    vector<array<int, 5>> cls = {
        {2,2,2,2,3}, {2,2,2,3,3}, {2,3,3,3,3},
        {1,2,3,3,3}, {2,2,3,3,3}, {1,2,2,3,3}
    };
    vector<string> names = {"041", "032", "014", "113", "023", "122"};
    // Always target K_5 = 50 (if hit, auto-climbs to 51, 52!)
    for (size_t i = 0; i < cls.size(); ++i) {
        auto G = build_q5(cls[i]);
        // Load existing K49 seed if available
        vector<int> seed49;
        string sfile = outdir + "/q5_" + names[i] + "_K49.txt";
        {
            ifstream f(sfile);
            string line;
            while (getline(f, line)) if (!line.empty() && line[0] != '#') seed49.push_back(stoi(line));
        }
        vector<thread> ths;
        vector<vector<int>> res(8);
        for (int t = 0; t < 8; ++t) {
            bool use_s = (!seed49.empty() && t < 3);
            ths.emplace_back([&, t, use_s]() {
                res[t] = solve_q5_gls(G, 50, use_s ? &seed49 : nullptr, sec, 500001 + i * 1997 + t * 131);
            });
        }
        for (auto& th : ths) th.join();
        vector<int> best = seed49;
        for (int t = 0; t < 8; ++t) if (res[t].size() > best.size()) best = res[t];
        int vc = verify(G, best);
        cout << "Q5_V2 " << names[i] << " v=[";
        for (int j = 0; j < 5; ++j) cout << (j ? "," : "") << cls[i][j];
        cout << "] deg=" << G.deg << " K5=" << best.size() << " M5=" << (7 * best.size())
             << " M_lift_I3=" << (7 * best.size() * 33) << " conf=" << vc << endl;
        if (vc == 0 && (int)best.size() >= 49) {
            ofstream f(outdir + "/q5v2_" + names[i] + "_K" + to_string(best.size()) + ".txt");
            f << "# v:"; for (int j = 0; j < 5; ++j) f << " " << cls[i][j]; f << "\n";
            f << "# fcs:"; for (int c : G.fcs) f << " " << c; f << "\n";
            for (int x : best) f << x << "\n";
        }
    }
    return 0;
}
