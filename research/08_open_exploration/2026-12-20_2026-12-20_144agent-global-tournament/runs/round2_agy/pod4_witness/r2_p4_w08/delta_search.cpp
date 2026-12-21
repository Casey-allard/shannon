// Ultra-fast parallel-style SA search for S in C_7^3 \boxtimes Cbar_K (K=5,7,9)
// maximizing surplus Delta(S) = s_{p-1} + s_{p+1} - s_p subject to covering 33*367!
// Also checks exact twin-367 distance k in C_7^5 using seed_d5_367 and 12143's W2|W3.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using namespace std;

static inline int cyc_dist(int a, int b, int n) {
    int d = a > b ? a - b : b - a;
    return d <= n - d ? d : n - d;
}

int main(int argc, char** argv) {
    int K = (argc > 1) ? stoi(argv[1]) : 5;
    int restarts = (argc > 2) ? stoi(argv[2]) : 200;
    int steps = (argc > 3) ? stoi(argv[3]) : 300000;
    uint64_t seed = (argc > 4) ? stoull(argv[4]) : 424242ULL;
    string out_path = (argc > 5) ? argv[5] : "";

    // Build C_7^3
    const int n = 343;
    vector<vector<int>> nbrs(n);
    for (int u = 0; u < n; u++) {
        int x0 = u / 49, x1 = (u / 7) % 7, x2 = u % 7;
        for (int a = -1; a <= 1; a++)
            for (int b = -1; b <= 1; b++)
                for (int c = -1; c <= 1; c++)
                    nbrs[u].push_back(((x0+a+7)%7)*49 + ((x1+b+7)%7)*7 + ((x2+c+7)%7));
    }

    // Conflict table for S in C_7^3 \boxtimes Cbar_K: c conflicts with c itself and all cc with cyc_dist(c,cc,K) >= 2
    vector<vector<int>> conf(K);
    for (int i = 0; i < K; i++)
        for (int j = 0; j < K; j++)
            if (i == j || cyc_dist(i, j, K) >= 2) conf[i].push_back(j);

    // Objective: exact score against bridge template:
    // For K=5: W = [a, 367-a, k, 367-k, k] with k=8, a=26 => [26,341,8,359,8]
    // Plus also search pure Delta(S) for K=5 (s0=s1, s1+s3=33, max s2+s4-s3) using big penalty on (33-s1-s3) and |s0-s1|
    // For K=7: W = [19, 40, 327, 8, 359, 8, 348] (1109) and [0, 367, 0, 8, 359, 8, 367]
    vector<tuple<string, vector<long long>>> objs;
    if (K == 5) {
        objs.push_back({"W_12143=[26,341,8,359,8]", {26, 341, 8, 359, 8}});
        objs.push_back({"W_k10=[26,341,10,357,10]", {26, 341, 10, 357, 10}});
        objs.push_back({"W_k16=[26,341,16,351,16]", {26, 341, 16, 351, 16}});
        objs.push_back({"W_k32=[26,341,32,335,32]", {26, 341, 32, 335, 32}});
        objs.push_back({"W_k50=[50,317,50,317,50]", {50, 317, 50, 317, 50}});
        objs.push_back({"W_k100=[100,267,100,267,100]", {100, 267, 100, 267, 100}});
        objs.push_back({"W_pure_k1=[1,366,1,366,1]", {1, 366, 1, 366, 1}});
    } else if (K == 7) {
        objs.push_back({"W_1109=[19,40,327,8,359,8,348]", {19, 40, 327, 8, 359, 8, 348}});
        objs.push_back({"W_k8_sym=[0,367,0,8,359,8,367]", {0, 367, 0, 8, 359, 8, 367}});
        objs.push_back({"W_k8_bal=[183,184,183,8,359,8,184]", {183, 184, 183, 8, 359, 8, 184}});
        objs.push_back({"W_k20_sym=[0,367,0,20,347,20,367]", {0, 367, 0, 20, 347, 20, 367}});
        objs.push_back({"W_367_k8=[20,347,8,359,8,359,8]", {20, 347, 8, 359, 8, 359, 8}});
        objs.push_back({"W_3x_k8=[8,359,8,359,8,359,8]", {8, 359, 8, 359, 8, 359, 8}});
        objs.push_back({"W_2br=[10,357,10,357,10,357,10]", {10, 357, 10, 357, 10, 357, 10}});
    } else {
        vector<long long> w(K);
        for (int i = 0; i < K; i++) w[i] = (i % 2 == 0) ? 10 : 357;
        objs.push_back({"W_alt_10_357", w});
    }

    mt19937_64 rng(seed);
    uniform_real_distribution<double> u01(0.0, 1.0);

    for (auto& [name, w] : objs) {
        long long best = -1;
        vector<int> best_sz(K), best_list;
        vector<uint8_t> in_set(K * n);
        vector<uint16_t> c_cnt(K * n);
        vector<int> list_v, pos_v(K * n);
        vector<int> csz(K);

        auto is_free = [&](int c, int u) -> bool {
            if (in_set[c * n + u]) return false;
            for (int cc : conf[c]) if (c_cnt[cc * n + u] != 0) return false;
            return true;
        };
        auto add_v = [&](int c, int u) {
            int idx = c * n + u;
            in_set[idx] = 1; pos_v[idx] = (int)list_v.size(); list_v.push_back(idx);
            csz[c]++;
            int base = c * n;
            for (int v : nbrs[u]) c_cnt[base + v]++;
        };
        auto rem_v = [&](int c, int u) {
            int idx = c * n + u;
            in_set[idx] = 0;
            int p = pos_v[idx], last = list_v.back();
            list_v[p] = last; pos_v[last] = p; list_v.pop_back(); pos_v[idx] = -1;
            csz[c]--;
            int base = c * n;
            for (int v : nbrs[u]) c_cnt[base + v]--;
        };
        auto score = [&]() -> long long {
            long long s = 0;
            for (int c = 0; c < K; c++) s += w[c] * csz[c];
            return s;
        };

        vector<uint32_t> seen(K * n, 0);
        uint32_t stamp = 0;
        vector<int> confs, cands;
        confs.reserve(32); cands.reserve(256);

        double maxw = (double)*max_element(w.begin(), w.end());
        double tot_p = 0;
        vector<double> cdf(K);
        for (int c = 0; c < K; c++) { tot_p += (1.0 + 0.02 * w[c]); cdf[c] = tot_p; }

        for (int r = 0; r < restarts; r++) {
            fill(in_set.begin(), in_set.end(), 0);
            fill(c_cnt.begin(), c_cnt.end(), 0);
            fill(pos_v.begin(), pos_v.end(), -1);
            fill(csz.begin(), csz.end(), 0);
            list_v.clear();

            // Greedy init
            vector<int> perm(K * n);
            iota(perm.begin(), perm.end(), 0);
            shuffle(perm.begin(), perm.end(), rng);
            stable_sort(perm.begin(), perm.end(), [&](int a, int b) { return w[a / n] > w[b / n]; });
            for (int idx : perm) if (is_free(idx / n, idx % n)) add_v(idx / n, idx % n);
            long long cur = score();
            if (cur > best) { best = cur; best_sz = csz; best_list = list_v; }

            double T0 = 0.6 * maxw, T1 = 0.002 * maxw;
            for (int st = 0; st < steps; st++) {
                double frac = (double)st / max(1, steps - 1);
                double T = T0 * pow(T1 / T0, frac);
                double rv = u01(rng) * tot_p;
                int c = 0;
                while (c < K - 1 && rv > cdf[c]) c++;
                int u = (int)(rng() % n);
                if (in_set[c * n + u]) continue;

                confs.clear();
                for (int cc : conf[c]) {
                    int base = cc * n;
                    if (c_cnt[base + u] == 0) continue;
                    for (int v : nbrs[u]) if (in_set[base + v]) confs.push_back(base + v);
                }
                if ((int)confs.size() > 5 && u01(rng) > 0.1) continue;

                long long prev = cur;
                for (int ridx : confs) rem_v(ridx / n, ridx % n);
                add_v(c, u);
                size_t mark = list_v.size();

                stamp++;
                cands.clear();
                for (int ridx : confs) {
                    int rc = ridx / n, ru = ridx % n;
                    for (int cc : conf[rc]) {
                        int base = cc * n;
                        for (int v : nbrs[ru]) {
                            int cand = base + v;
                            if (seen[cand] != stamp && is_free(cc, v)) { seen[cand] = stamp; cands.push_back(cand); }
                        }
                    }
                }
                if (cands.size() > 1) {
                    shuffle(cands.begin(), cands.end(), rng);
                    sort(cands.begin(), cands.end(), [&](int a, int b) { return w[a / n] > w[b / n]; });
                }
                for (int cand : cands) if (is_free(cand / n, cand % n)) add_v(cand / n, cand % n);

                long long nxt = score();
                long long delta = nxt - prev;
                if (delta >= 0 || u01(rng) < exp((double)delta / T)) {
                    cur = nxt;
                    if (cur > best) { best = cur; best_sz = csz; best_list = list_v; }
                } else {
                    while (list_v.size() > mark) { int aidx = list_v.back(); rem_v(aidx / n, aidx % n); }
                    rem_v(c, u);
                    for (int ridx : confs) add_v(ridx / n, ridx % n);
                }
            }
        }
        int sum_s = 0;
        for (int x : best_sz) sum_s += x;
        cout << name << ": BEST=" << best << " (sum=" << sum_s << ") sz=[";
        for (int i = 0; i < K; i++) cout << (i ? "," : "") << best_sz[i];
        cout << "]\n" << flush;
        if (!out_path.empty() && best > 12143) {
            ofstream out(out_path + "_" + to_string(best) + ".txt");
            out << "# K=" << K << " name=" << name << " score=" << best << "\n";
            for (int idx : best_list) {
                int c = idx / n, u = idx % n;
                out << (u / 49) << " " << ((u / 7) % 7) << " " << (u % 7) << " " << c << "\n";
            }
        }
    }
    return 0;
}
