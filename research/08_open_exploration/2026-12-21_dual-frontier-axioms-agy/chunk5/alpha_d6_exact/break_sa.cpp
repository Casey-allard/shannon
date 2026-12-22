// Ultra-aggressive multi-strategy SA + ILS + Tabu + pair-swap + ruin-and-recreate
// maximizing x^T A x = sum_o a[o] * n_o(I) over nonempty I in IS(C_7^3).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <numeric>
#include <random>
#include <set>
#include <tuple>
#include <vector>

using namespace std;

static constexpr int Q = 7;
static constexpr int N = 343;
static constexpr int NO = 17;

int pair_orb[N][N];
int nb_list[N][27];
uint64_t nb_mask[N][6];
int coords[N][3];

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
    memset(nb_mask, 0, sizeof(nb_mask));
    for (int i = 0; i < N; ++i) {
        coords[i][0] = i / 49; coords[i][1] = (i / 7) % 7; coords[i][2] = i % 7;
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
                    nb_mask[i][j >> 6] |= (1ULL << (j & 63));
                }
        for (int j = 0; j < N; ++j) {
            pair_orb[i][j] = orb_id((coords[j][0]-coords[i][0]+Q)%Q,
                                    (coords[j][1]-coords[i][1]+Q)%Q,
                                    (coords[j][2]-coords[i][2]+Q)%Q);
        }
    }
}

int main(int argc, char** argv) {
    init_graph();
    int min_sz = (argc >= 2) ? atoi(argv[1]) : 1;
    int max_sz = (argc >= 3) ? atoi(argv[2]) : 33;
    int n_restarts = (argc >= 4) ? atoi(argv[3]) : 400;
    int n_steps = (argc >= 5) ? atoi(argv[4]) : 120000;
    uint64_t seed = (argc >= 6) ? strtoull(argv[5], nullptr, 10) : 20261222ULL;
    mt19937_64 rng(seed);

    double a[NO];
    for (int i = 0; i < NO; ++i) if (!(cin >> a[i])) return 1;

    double scale = 1e-12;
    for (int i = 0; i < NO; ++i) scale = max(scale, fabs(a[i]));

    double gbest = -1e300;
    vector<int> gbest_sel;
    set<vector<int>> top_vecs;
    vector<pair<double, vector<int>>> saved;
    uniform_real_distribution<double> u01(0.0, 1.0);

    for (int r = 0; r < n_restarts; ++r) {
        int block_cnt[N]; memset(block_cnt, 0, sizeof(block_cnt));
        double phi[N]; memset(phi, 0, sizeof(phi));
        vector<int> sel;
        double cur = 0.0;

        auto add_v = [&](int u) {
            cur += 2.0 * phi[u] + a[0];
            sel.push_back(u);
            for (int k = 0; k < 27; ++k) block_cnt[nb_list[u][k]]++;
            for (int w = 0; w < N; ++w) { int o = pair_orb[w][u]; if (o >= 0) phi[w] += a[o]; }
        };
        auto rem_idx = [&](int idx) {
            int u = sel[idx];
            sel[idx] = sel.back(); sel.pop_back();
            for (int k = 0; k < 27; ++k) block_cnt[nb_list[u][k]]--;
            for (int w = 0; w < N; ++w) { int o = pair_orb[w][u]; if (o >= 0) phi[w] -= a[o]; }
            cur -= 2.0 * phi[u] + a[0];
        };

        // Diverse initializations
        int init_mode = r % 4;
        if (init_mode == 0) {
            // Random greedy maximal
            vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
            shuffle(ord.begin(), ord.end(), rng);
            for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
        } else if (init_mode == 1) {
            // Objective-biased greedy starting from 0
            add_v(0);
            while ((int)sel.size() < max_sz) {
                int bw = -1; double bd = -1e300;
                for (int w = 0; w < N; ++w) {
                    if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.6 * scale;
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                }
                if (bw < 0) break;
                add_v(bw);
            }
        } else if (init_mode == 2) {
            // Quasi-lattice / sublattice start: {x : (c0 x0 + c1 x1 + c2 x2) mod 7 in S}
            add_v(0);
            int c0 = 1 + (int)(rng() % 3), c1 = 1 + (int)(rng() % 3), c2 = 1 + (int)(rng() % 3);
            if (rng() & 1) c1 = 7 - c1;
            if (rng() & 1) c2 = 7 - c2;
            vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
            sort(ord.begin(), ord.end(), [&](int u, int v){
                int hu = (c0*coords[u][0] + c1*coords[u][1] + c2*coords[u][2]) % 7;
                int hv = (c0*coords[v][0] + c1*coords[v][1] + c2*coords[v][2]) % 7;
                return hu < hv;
            });
            for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
        } else {
            // Start from 2 vertices at high-positive orbit 002 or 012, greedy fill
            add_v(0);
            int picks[] = {2, 5, 9, 12, 16, 51, 54, 100};
            int p2 = picks[rng() % 8];
            if (block_cnt[p2] == 0) add_v(p2);
            vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
            shuffle(ord.begin(), ord.end(), rng);
            for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
        }
        if ((int)sel.size() < min_sz) continue;

        double T0 = scale * (0.2 + 0.5 * (r % 6));
        double T1 = 0.0001 * scale;
        double lrat = log(T1 / T0);
        double lbest = cur; vector<int> lbest_sel = sel;

        // Track periodic reheats (ILS style!)
        int cycle = n_steps / 3;
        for (int st = 0; st < n_steps; ++st) {
            int cst = st % cycle;
            double T = T0 * exp(lrat * cst / (double)cycle);
            if (cst == 0 && st > 0) {
                // Kick from lbest_sel: drop 4..8 random vertices, greedily refill
                while (!sel.empty()) rem_idx((int)sel.size() - 1);
                for (int u : lbest_sel) add_v(u);
                int k = min((int)sel.size(), 4 + (int)(rng() % 5));
                for (int t = 0; t < k; ++t) rem_idx((int)(rng() % sel.size()));
                vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
                shuffle(ord.begin(), ord.end(), rng);
                for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
                continue;
            }
            int mv = (int)(rng() % 24);
            if (mv < 3 && (int)sel.size() < max_sz) {
                int cands[N], nc = 0;
                for (int u = 0; u < N; ++u) if (block_cnt[u] == 0) cands[nc++] = u;
                if (nc > 0) {
                    int u = cands[rng() % nc];
                    double d = 2.0 * phi[u] + a[0];
                    if (d >= 0 || u01(rng) < exp(d / T)) add_v(u);
                }
            } else if (mv < 6 && (int)sel.size() > min_sz) {
                int idx = (int)(rng() % sel.size());
                int u = sel[idx];
                double d = -2.0 * (phi[u] - a[0]) - a[0];
                if (d >= 0 || u01(rng) < exp(d / T)) rem_idx(idx);
            } else if (mv < 14 && !sel.empty()) {
                // 1-1 swap
                int idx = (int)(rng() % sel.size());
                int u = sel[idx]; double old = cur;
                rem_idx(idx);
                int cands[N], nc = 0;
                for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u) cands[nc++] = w;
                if (nc == 0) { add_v(u); continue; }
                int v = cands[rng() % nc];
                double d = (cur + 2.0 * phi[v] + a[0]) - old;
                if (d >= 0 || u01(rng) < exp(d / T)) add_v(v);
                else add_v(u);
            } else if (mv < 18 && sel.size() >= 1) {
                // 1-for-k (try adding a vertex that kicks out its neighbors!)
                int v = (int)(rng() % N);
                if (block_cnt[v] == 0) {
                    if ((int)sel.size() < max_sz) {
                        double d = 2.0 * phi[v] + a[0];
                        if (d >= 0 || u01(rng) < exp(d / T)) add_v(v);
                    }
                    continue;
                }
                // Find conflicting vertices in sel
                vector<int> conf;
                for (int i = (int)sel.size() - 1; i >= 0; --i) {
                    int u = sel[i];
                    if ((nb_mask[v][u >> 6] >> (u & 63)) & 1ULL) conf.push_back(i);
                }
                if (conf.size() > 4) continue;
                double old = cur;
                vector<int> dropped;
                for (int idx : conf) { dropped.push_back(sel[idx]); rem_idx(idx); }
                add_v(v);
                int na = 1;
                // Greedily refill up to 2 best vertices if improving
                for (int t = 0; t < 3 && (int)sel.size() < max_sz; ++t) {
                    int bw = -1; double bd = ((int)sel.size() < min_sz) ? -1e300 : 0.0;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0];
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw < 0) break;
                    add_v(bw); na++;
                }
                if ((int)sel.size() < min_sz || (int)sel.size() > max_sz || (cur < old && u01(rng) >= exp((cur - old) / T))) {
                    for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                    for (int u : dropped) add_v(u);
                }
            } else if (mv < 21 && sel.size() >= 2) {
                // 2-2 swap with best refill
                double old = cur;
                int i1 = (int)(rng() % sel.size()); int u1 = sel[i1]; rem_idx(i1);
                int i2 = (int)(rng() % sel.size()); int u2 = sel[i2]; rem_idx(i2);
                int na = 0;
                for (int t = 0; t < 2 && (int)sel.size() < max_sz; ++t) {
                    int bw = -1; double bd = -1e300;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.1 * T;
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw >= 0) { add_v(bw); na++; }
                }
                if ((int)sel.size() < min_sz || (int)sel.size() > max_sz || (cur < old && u01(rng) >= exp((cur - old) / T))) {
                    for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                    add_v(u2); add_v(u1);
                }
            } else if (sel.size() >= 5) {
                // Ruin-and-recreate (3..6 vertices)
                double old = cur;
                int k = min((int)sel.size(), 3 + (int)(rng() % 4));
                vector<int> dropped;
                for (int t = 0; t < k; ++t) {
                    int idx = (int)(rng() % sel.size());
                    dropped.push_back(sel[idx]); rem_idx(idx);
                }
                int na = 0;
                while ((int)sel.size() < max_sz) {
                    int bw = -1; double bd = ((int)sel.size() < min_sz) ? -1e300 : 0.0;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0];
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw < 0) break;
                    add_v(bw); na++;
                }
                if ((int)sel.size() < min_sz || (cur < old && u01(rng) >= exp((cur - old) / T))) {
                    for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                    for (int u : dropped) add_v(u);
                }
            }
            if ((int)sel.size() >= min_sz && (int)sel.size() <= max_sz && cur > lbest + 1e-12) {
                lbest = cur; lbest_sel = sel;
            }
        }
        // Exhaustive local polish (add, remove, 1-1 swap, 1-2 force-insert)
        while (!sel.empty()) rem_idx((int)sel.size() - 1);
        for (int u : lbest_sel) add_v(u);
        bool imp = true;
        while (imp) {
            imp = false;
            for (int u = 0; u < N && (int)sel.size() < max_sz; ++u)
                if (block_cnt[u] == 0 && 2.0 * phi[u] + a[0] > 1e-11) { add_v(u); imp = true; }
            for (int i = (int)sel.size() - 1; i >= 0 && (int)sel.size() > min_sz; --i) {
                int u = sel[i];
                if (-2.0 * (phi[u] - a[0]) - a[0] > 1e-11) { rem_idx(i); imp = true; }
            }
            if (imp) continue;
            // Exact best 1-1 swap
            for (int i = 0; i < (int)sel.size(); ++i) {
                int u = sel[i]; double old = cur; rem_idx(i);
                int bw = -1; double bd = 1e-11;
                for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u) {
                    double d = cur + 2.0 * phi[w] + a[0] - old;
                    if (d > bd) { bd = d; bw = w; }
                }
                if (bw >= 0) { add_v(bw); imp = true; break; }
                add_v(u);
            }
            if (imp) continue;
            // Exact force-insert of any vertex kicking out <= 3 neighbors
            for (int v = 0; v < N; ++v) {
                if (block_cnt[v] == 0) continue;
                vector<int> conf;
                for (int i = (int)sel.size() - 1; i >= 0; --i) {
                    int u = sel[i];
                    if ((nb_mask[v][u >> 6] >> (u & 63)) & 1ULL) conf.push_back(i);
                }
                if (conf.size() > 3) continue;
                double old = cur;
                vector<int> dropped;
                for (int idx : conf) { dropped.push_back(sel[idx]); rem_idx(idx); }
                add_v(v);
                int na = 1;
                while ((int)sel.size() < max_sz) {
                    int bw = -1; double bd = ((int)sel.size() < min_sz) ? -1e300 : 1e-12;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0];
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw < 0) break;
                    add_v(bw); na++;
                }
                if ((int)sel.size() >= min_sz && (int)sel.size() <= max_sz && cur > old + 1e-11) {
                    imp = true; break;
                }
                for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                for (int u : dropped) add_v(u);
            }
        }
        // Verify zero conflicts & exact count
        int cnt[NO]; memset(cnt, 0, sizeof(cnt));
        for (int u : sel) for (int v : sel) {
            int o = pair_orb[u][v];
            if (o < 0) { cerr << "CONFLICT!\n"; return 2; }
            cnt[o]++;
        }
        double ex = 0; for (int i = 0; i < NO; ++i) ex += a[i] * cnt[i];
        vector<int> cv(cnt, cnt + NO);
        if (top_vecs.insert(cv).second) saved.push_back({ex, cv});
        if (ex > gbest + 1e-12) {
            gbest = ex; gbest_sel = sel;
        }
    }
    sort(saved.begin(), saved.end(), [](const auto& x, const auto& y){ return x.first > y.first; });
    int cnt[NO]; memset(cnt, 0, sizeof(cnt));
    for (int u : gbest_sel) for (int v : gbest_sel) cnt[pair_orb[u][v]]++;
    cout.precision(12);
    cout << "GBEST " << gbest << " SIZE " << gbest_sel.size();
    for (int i = 0; i < NO; ++i) cout << " " << cnt[i];
    cout << "\n";
    cout << "VERTS";
    for (int u : gbest_sel) cout << " " << u;
    cout << "\n";
    int n_out = min((int)saved.size(), 10);
    for (int i = 0; i < n_out; ++i) {
        cout << "TOP " << saved[i].first;
        for (int j = 0; j < NO; ++j) cout << " " << saved[i].second[j];
        cout << "\n";
    }
    return 0;
}
