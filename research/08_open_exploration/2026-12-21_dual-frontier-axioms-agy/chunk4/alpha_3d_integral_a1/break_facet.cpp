// Ruthless adversarial solver for max_{I in IS(C_7^3), |I|>=min_sz} sum_o a[o]*n_o(I).
// Includes: add, remove, 1-1 swap, 2-1, 1-2, 2-2 swaps, and ruin-and-recreate!
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <numeric>
#include <random>
#include <tuple>
#include <vector>

using namespace std;

static constexpr int Q = 7;
static constexpr int N = 343;
static constexpr int NO = 17;

int pair_orb[N][N];
int nb_list[N][27];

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
    int coords[N][3];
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
                    nb_list[i][cnt++] = x*49 + y*7 + z;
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
    int n_restarts = (argc >= 4) ? atoi(argv[3]) : 300;
    int n_steps = (argc >= 5) ? atoi(argv[4]) : 80000;
    uint64_t seed = (argc >= 6) ? strtoull(argv[5], nullptr, 10) : 42ULL;
    mt19937_64 rng(seed);
    double a[NO];
    for (int i = 0; i < NO; ++i) if (!(cin >> a[i])) return 1;

    double scale = 1e-12;
    for (int i = 0; i < NO; ++i) scale = max(scale, fabs(a[i]));

    double gbest = -1e300;
    vector<int> gbest_sel;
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

        // Random initial IS (greedy maximal)
        vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
        shuffle(ord.begin(), ord.end(), rng);
        for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
        if ((int)sel.size() < min_sz) continue;

        double T0 = 0.8 * scale * (0.3 + 0.7 * (r % 5));
        double T1 = 0.0005 * scale;
        double lrat = log(T1 / T0);
        double lbest = cur; vector<int> lbest_sel = sel;

        for (int st = 0; st < n_steps; ++st) {
            double T = T0 * exp(lrat * st / (double)n_steps);
            int mv = (int)(rng() % 20);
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
            } else if (mv < 14) {
                // 1-for-1 swap
                if (sel.empty()) continue;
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
            } else if (mv < 18 && sel.size() >= 2) {
                // 2-for-2 swap (or 2-for-1 / 2-for-3)
                double old = cur;
                int i1 = (int)(rng() % sel.size());
                int u1 = sel[i1]; rem_idx(i1);
                int i2 = (int)(rng() % sel.size());
                int u2 = sel[i2]; rem_idx(i2);
                int added[3], na = 0;
                int tgt = (mv == 14 && (int)sel.size() + 3 <= max_sz) ? 3 : ((mv == 15 && (int)sel.size() + 1 >= min_sz) ? 1 : 2);
                for (int t = 0; t < tgt; ++t) {
                    int bw = -1; double bd = -1e300;
                    for (int w = 0; w < N; ++w) {
                        if (block_cnt[w] == 0) {
                            double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.1 * T;
                            if (sc > bd) { bd = sc; bw = w; }
                        }
                    }
                    if (bw >= 0) { add_v(bw); added[na++] = (int)sel.size() - 1; }
                }
                if ((int)sel.size() < min_sz || (int)sel.size() > max_sz || (cur < old && u01(rng) >= exp((cur - old) / T))) {
                    for (int t = na - 1; t >= 0; --t) rem_idx((int)sel.size() - 1);
                    add_v(u2); add_v(u1);
                }
            } else if (sel.size() >= 5) {
                // Ruin-and-recreate: drop 3..5 random vertices, greedily refill with best-score!
                double old = cur;
                int k = 3 + (int)(rng() % 3);
                k = min(k, (int)sel.size());
                vector<int> dropped;
                for (int t = 0; t < k; ++t) {
                    int idx = (int)(rng() % sel.size());
                    dropped.push_back(sel[idx]);
                    rem_idx(idx);
                }
                int na = 0;
                while ((int)sel.size() < max_sz) {
                    int bw = -1; double bd = ((int)sel.size() < min_sz) ? -1e300 : 0.0;
                    for (int w = 0; w < N; ++w) {
                        if (block_cnt[w] == 0) {
                            double sc = 2.0 * phi[w] + a[0];
                            if (sc > bd) { bd = sc; bw = w; }
                        }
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
        // Exact recompute
        int cnt[NO]; memset(cnt, 0, sizeof(cnt));
        for (int u : lbest_sel) for (int v : lbest_sel) {
            int o = pair_orb[u][v];
            if (o < 0) { cerr << "CONFLICT!\n"; return 2; }
            cnt[o]++;
        }
        double ex = 0; for (int i = 0; i < NO; ++i) ex += a[i] * cnt[i];
        if ((int)lbest_sel.size() >= min_sz && (int)lbest_sel.size() <= max_sz && ex > gbest + 1e-12) {
            gbest = ex; gbest_sel = lbest_sel;
        }
    }
    int cnt[NO]; memset(cnt, 0, sizeof(cnt));
    for (int u : gbest_sel) for (int v : gbest_sel) cnt[pair_orb[u][v]]++;
    cout.precision(12);
    cout << "GBEST " << gbest << " SIZE " << gbest_sel.size();
    for (int i = 0; i < NO; ++i) cout << " " << cnt[i];
    cout << "\n";
    return 0;
}
