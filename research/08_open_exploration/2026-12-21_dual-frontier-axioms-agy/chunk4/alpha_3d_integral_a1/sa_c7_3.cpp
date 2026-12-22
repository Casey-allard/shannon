// Fast adversarial SA maximizing sum_{u,v in I} c[orb(u-v)] over I in IS(C_7^3).
// Usage: ./sa_c7_3 <mode> ...
//   mode = opt  : reads 17 doubles (a_n on counts), runs multi-start SA, prints best val, |I|, 17 counts, and vertices.
//   mode = samp : reads seed files or none, generates many diverse extremal/random IS.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

static constexpr int Q = 7;
static constexpr int N = 343;
static constexpr int NO = 17;

int pair_orb[N][N];
int nb_list[N][27];
int coords[N][3];

struct Bit343 {
    uint64_t w[6] = {0,0,0,0,0,0};
    inline void set(int i) { w[i >> 6] |= (1ULL << (i & 63)); }
    inline void clr(int i) { w[i >> 6] &= ~(1ULL << (i & 63)); }
    inline bool test(int i) const { return (w[i >> 6] >> (i & 63)) & 1ULL; }
};

Bit343 nb_mask[N];

void init_graph() {
    vector<tuple<int,int,int>> orb_coords;
    for (int a = 0; a <= 3; ++a)
        for (int b = a; b <= 3; ++b)
            for (int c = b; c <= 3; ++c) {
                if (c <= 1 && !(a==0 && b==0 && c==0)) continue;
                orb_coords.push_back({a,b,c});
            }
    auto orb_id = [&](int dx, int dy, int dz) -> int {
        int a = min(dx, Q-dx), b = min(dy, Q-dy), c = min(dz, Q-dz);
        if (a > b) swap(a, b);
        if (b > c) swap(b, c);
        if (a > b) swap(a, b);
        if (c <= 1 && !(a==0 && b==0 && c==0)) return -1;
        for (int i = 0; i < NO; ++i)
            if (orb_coords[i] == make_tuple(a,b,c)) return i;
        return -1;
    };
    for (int i = 0; i < N; ++i) {
        coords[i][0] = i / 49;
        coords[i][1] = (i / 7) % 7;
        coords[i][2] = i % 7;
    }
    for (int i = 0; i < N; ++i) {
        int cnt = 0;
        for (int dx = -1; dx <= 1; ++dx)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dz = -1; dz <= 1; ++dz) {
                    int x = (coords[i][0] + dx + Q) % Q;
                    int y = (coords[i][1] + dy + Q) % Q;
                    int z = (coords[i][2] + dz + Q) % Q;
                    int j = x*49 + y*7 + z;
                    nb_list[i][cnt++] = j;
                    nb_mask[i].set(j);
                }
        for (int j = 0; j < N; ++j) {
            int dx = (coords[j][0] - coords[i][0] + Q) % Q;
            int dy = (coords[j][1] - coords[i][1] + Q) % Q;
            int dz = (coords[j][2] - coords[i][2] + Q) % Q;
            pair_orb[i][j] = orb_id(dx, dy, dz);
        }
    }
}

void compute_counts(const vector<int>& sel, int out[NO]) {
    memset(out, 0, NO * sizeof(int));
    for (int a : sel)
        for (int b : sel)
            out[pair_orb[a][b]]++;
}

int main(int argc, char** argv) {
    init_graph();
    // Read lines: each line has 17 doubles (a_n), plus optional restarts/steps in argv
    int n_restarts = (argc >= 2) ? atoi(argv[1]) : 80;
    int n_steps = (argc >= 3) ? atoi(argv[2]) : 25000;
    uint64_t seed = (argc >= 4) ? strtoull(argv[3], nullptr, 10) : 123456789ULL;
    mt19937_64 rng(seed);

    double a[NO];
    for (int i = 0; i < NO; ++i) {
        if (!(cin >> a[i])) return 1;
    }

    // Track distinct top vectors
    set<vector<int>> seen;
    vector<pair<double, vector<int>>> saved;
    double global_best = -1e300;
    vector<int> global_best_sel;
    int global_best_cnt[NO];
    memset(global_best_cnt, 0, sizeof(global_best_cnt));

    // Also include empty set check
    if (0.0 > global_best) {
        global_best = 0.0;
        global_best_sel.clear();
    }

    for (int r = 0; r < n_restarts; ++r) {
        int block_cnt[N];
        memset(block_cnt, 0, sizeof(block_cnt));
        bool in_sel[N];
        memset(in_sel, 0, sizeof(in_sel));
        vector<int> sel;
        // Random greedy initial IS (for first few restarts, bias toward size 30-33)
        vector<int> order(N);
        iota(order.begin(), order.end(), 0);
        shuffle(order.begin(), order.end(), rng);
        for (int v : order) {
            if (block_cnt[v] == 0) {
                sel.push_back(v);
                in_sel[v] = true;
                for (int k = 0; k < 27; ++k) block_cnt[nb_list[v][k]]++;
            }
        }
        // Maintain potential phi[u] = sum_{v in sel} (pair_orb[u][v] >= 0 ? a[pair_orb[u][v]] : 0)
        double phi[N];
        for (int u = 0; u < N; ++u) {
            double s = 0.0;
            for (int v : sel) {
                int o = pair_orb[u][v];
                if (o >= 0) s += a[o];
            }
            phi[u] = s;
        }
        double cur_val = 0.0;
        for (int v : sel) cur_val += phi[v];

        auto add_v = [&](int u) {
            cur_val += 2.0 * phi[u] + a[0];
            sel.push_back(u);
            in_sel[u] = true;
            for (int k = 0; k < 27; ++k) block_cnt[nb_list[u][k]]++;
            for (int w = 0; w < N; ++w) {
                int o = pair_orb[w][u];
                if (o >= 0) phi[w] += a[o];
            }
        };
        auto rem_idx = [&](int idx) {
            int u = sel[idx];
            sel[idx] = sel.back();
            sel.pop_back();
            in_sel[u] = false;
            for (int k = 0; k < 27; ++k) block_cnt[nb_list[u][k]]--;
            for (int w = 0; w < N; ++w) {
                int o = pair_orb[w][u];
                if (o >= 0) phi[w] -= a[o];
            }
            cur_val -= 2.0 * phi[u] + a[0];
        };

        double scale = 1e-12;
        for (int i = 0; i < NO; ++i) scale = max(scale, fabs(a[i]));
        double T0 = 2.5 * scale * (1.0 + 0.5 * (r % 5));
        double T1 = 0.002 * scale;
        double log_ratio = log(T1 / T0);

        double local_best = cur_val;
        vector<int> local_best_sel = sel;

        uniform_real_distribution<double> u01(0.0, 1.0);
        for (int st = 0; st < n_steps; ++st) {
            double T = T0 * exp(log_ratio * st / (double)n_steps);
            int mv = (int)(rng() % 10);
            if (mv < 2) {
                // Add random free vertex
                int cands[N]; int nc = 0;
                for (int u = 0; u < N; ++u) if (block_cnt[u] == 0) cands[nc++] = u;
                if (nc == 0) continue;
                int u = cands[rng() % nc];
                double delta = 2.0 * phi[u] + a[0];
                if (delta >= 0.0 || u01(rng) < exp(delta / T)) {
                    add_v(u);
                }
            } else if (mv < 4) {
                // Remove random vertex
                if (sel.empty()) continue;
                int idx = (int)(rng() % sel.size());
                int u = sel[idx];
                double delta = -2.0 * (phi[u] - a[0]) - a[0];
                if (delta >= 0.0 || u01(rng) < exp(delta / T)) {
                    rem_idx(idx);
                }
            } else if (mv < 9) {
                // 1-for-1 swap: remove u, add v with block_cnt[v] == 0 or (block_cnt[v] == 1 && adj(u,v))
                if (sel.empty()) continue;
                int idx = (int)(rng() % sel.size());
                int u = sel[idx];
                // Temporarily remove u
                rem_idx(idx);
                int cands[N]; int nc = 0;
                for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u) cands[nc++] = w;
                if (nc == 0) {
                    add_v(u);
                    continue;
                }
                int v = cands[rng() % nc];
                double old_val = cur_val + 2.0 * phi[u] + a[0];
                double new_val = cur_val + 2.0 * phi[v] + a[0];
                double delta = new_val - old_val;
                if (delta >= 0.0 || u01(rng) < exp(delta / T)) {
                    add_v(v);
                } else {
                    add_v(u);
                }
            } else {
                // Targeted 1-for-2 or best-improving greedy polish
                if (sel.empty()) continue;
                int idx = (int)(rng() % sel.size());
                int u = sel[idx];
                double old_val = cur_val;
                rem_idx(idx);
                int best1 = -1; double best1_d = -1e300;
                for (int w = 0; w < N; ++w) {
                    if (block_cnt[w] == 0) {
                        double d = 2.0 * phi[w] + a[0];
                        if (d > best1_d) { best1_d = d; best1 = w; }
                    }
                }
                if (best1 >= 0) {
                    add_v(best1);
                    // Try adding a second free vertex!
                    int best2 = -1; double best2_d = 0.0;
                    for (int w = 0; w < N; ++w) {
                        if (block_cnt[w] == 0) {
                            double d = 2.0 * phi[w] + a[0];
                            if (d > best2_d) { best2_d = d; best2 = w; }
                        }
                    }
                    if (best2 >= 0) add_v(best2);
                    double delta = cur_val - old_val;
                    if (delta < 0.0 && u01(rng) >= exp(delta / T)) {
                        if (best2 >= 0) rem_idx((int)sel.size() - 1);
                        rem_idx((int)sel.size() - 1);
                        add_v(u);
                    }
                } else {
                    add_v(u);
                }
            }

            if (cur_val > local_best + 1e-12) {
                local_best = cur_val;
                local_best_sel = sel;
            }
        }
        // Final exact greedy polish (1-for-1, add, remove)
        int block_p[N]; memset(block_p, 0, sizeof(block_p));
        sel = local_best_sel;
        for (int v : sel) for (int k = 0; k < 27; ++k) block_p[nb_list[v][k]]++;
        for (int u = 0; u < N; ++u) {
            double s = 0.0;
            for (int v : sel) { int o = pair_orb[u][v]; if (o >= 0) s += a[o]; }
            phi[u] = s;
        }
        cur_val = 0.0; for (int v : sel) cur_val += phi[v];
        memcpy(block_cnt, block_p, sizeof(block_cnt));
        bool imp = true;
        while (imp) {
            imp = false;
            // Try add
            for (int u = 0; u < N; ++u) {
                if (block_cnt[u] == 0 && 2.0 * phi[u] + a[0] > 1e-11) {
                    add_v(u); imp = true;
                }
            }
            // Try remove
            for (int i = (int)sel.size() - 1; i >= 0; --i) {
                int u = sel[i];
                double d = -2.0 * (phi[u] - a[0]) - a[0];
                if (d > 1e-11) {
                    rem_idx(i); imp = true;
                }
            }
            // Try best 1-for-1 swap
            for (int i = 0; i < (int)sel.size(); ++i) {
                int u = sel[i];
                double old_val = cur_val;
                rem_idx(i);
                int best_w = -1; double best_d = 1e-11;
                for (int w = 0; w < N; ++w) {
                    if (block_cnt[w] == 0 && w != u) {
                        double nv = cur_val + 2.0 * phi[w] + a[0];
                        if (nv - old_val > best_d) { best_d = nv - old_val; best_w = w; }
                    }
                }
                if (best_w >= 0) {
                    add_v(best_w); imp = true; break;
                } else {
                    add_v(u);
                }
            }
        }
        // Verify zero conflicts & exact count
        for (size_t i = 0; i < sel.size(); ++i)
            for (size_t j = i + 1; j < sel.size(); ++j)
                if (pair_orb[sel[i]][sel[j]] < 0) { cerr << "CONFLICT!\n"; return 2; }
        int cnt[NO]; compute_counts(sel, cnt);
        double exact_val = 0.0; for (int i = 0; i < NO; ++i) exact_val += a[i] * cnt[i];
        vector<int> cv(cnt, cnt + NO);
        if (seen.insert(cv).second) {
            saved.push_back({exact_val, cv});
        }
        if (exact_val > global_best + 1e-12) {
            global_best = exact_val;
            global_best_sel = sel;
            memcpy(global_best_cnt, cnt, sizeof(cnt));
        }
    }

    sort(saved.begin(), saved.end(), [](const auto& x, const auto& y){ return x.first > y.first; });
    int n_out = min((int)saved.size(), 40);
    cout.precision(12);
    cout << "BEST " << global_best << " " << global_best_sel.size() << " " << n_out << "\n";
    for (int i = 0; i < n_out; ++i) {
        cout << "VEC " << saved[i].first;
        for (int j = 0; j < NO; ++j) cout << " " << saved[i].second[j];
        cout << "\n";
    }
    return 0;
}
