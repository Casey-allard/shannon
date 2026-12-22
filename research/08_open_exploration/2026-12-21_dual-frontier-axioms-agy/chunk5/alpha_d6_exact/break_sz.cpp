// Targeted size-range SA/ILS for C_7^3 with soft size-target penalty so k=30..33 are ACTUALLY reached and deeply explored!
// Also accepts an optional seed set per restart via random MILP/size-maximizing warm-start!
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
    int tgt_sz = (argc >= 2) ? atoi(argv[1]) : 32;
    int n_restarts = (argc >= 3) ? atoi(argv[2]) : 160;
    int n_steps = (argc >= 4) ? atoi(argv[3]) : 120000;
    uint64_t seed = (argc >= 5) ? strtoull(argv[4], nullptr, 10) : 77777ULL;
    double pen = (argc >= 6) ? atof(argv[5]) : 2.0;  // penalty per |size - tgt_sz|
    mt19937_64 rng(seed);

    double a[NO];
    for (int i = 0; i < NO; ++i) if (!(cin >> a[i])) return 1;

    double gbest = -1e300;
    int gbest_sz = -1;
    vector<int> gbest_sel;
    set<vector<int>> seen_vecs;
    vector<pair<double, vector<int>>> saved;
    uniform_real_distribution<double> u01(0.0, 1.0);

    double scale = 1e-12;
    for (int i = 0; i < NO; ++i) scale = max(scale, fabs(a[i]));

    for (int r = 0; r < n_restarts; ++r) {
        int block_cnt[N]; memset(block_cnt, 0, sizeof(block_cnt));
        double phi[N]; memset(phi, 0, sizeof(phi));
        vector<int> sel;
        double raw = 0.0;

        auto score_fn = [&](double rw, int sz) -> double {
            return rw - pen * fabs((double)(sz - tgt_sz));
        };
        auto add_v = [&](int u) {
            raw += 2.0 * phi[u] + a[0];
            sel.push_back(u);
            for (int k = 0; k < 27; ++k) block_cnt[nb_list[u][k]]++;
            for (int w = 0; w < N; ++w) { int o = pair_orb[w][u]; if (o >= 0) phi[w] += a[o]; }
        };
        auto rem_idx = [&](int idx) {
            int u = sel[idx];
            sel[idx] = sel.back(); sel.pop_back();
            for (int k = 0; k < 27; ++k) block_cnt[nb_list[u][k]]--;
            for (int w = 0; w < N; ++w) { int o = pair_orb[w][u]; if (o >= 0) phi[w] -= a[o]; }
            raw -= 2.0 * phi[u] + a[0];
        };

        // Start from random maximal IS, then optionally pump UP toward tgt_sz with random 1-for-2 / ruin-recreate
        vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
        shuffle(ord.begin(), ord.end(), rng);
        for (int v : ord) if (block_cnt[v] == 0) add_v(v);

        // Quick size-climbing warm-up (if tgt_sz >= 30)
        if (tgt_sz >= 29) {
            for (int st = 0; st < 2000 && (int)sel.size() < tgt_sz; ++st) {
                int v = (int)(rng() % N);
                if (block_cnt[v] == 0) { add_v(v); continue; }
                vector<int> conf;
                for (int i = (int)sel.size() - 1; i >= 0; --i) {
                    int u = sel[i];
                    if ((nb_mask[v][u >> 6] >> (u & 63)) & 1ULL) conf.push_back(i);
                }
                if (conf.size() > 2) continue;
                int old_sz = (int)sel.size();
                vector<int> drop;
                for (int idx : conf) { drop.push_back(sel[idx]); rem_idx(idx); }
                add_v(v);
                int na = 1;
                vector<int> cands;
                for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) cands.push_back(w);
                shuffle(cands.begin(), cands.end(), rng);
                for (int w : cands) if (block_cnt[w] == 0 && (int)sel.size() < tgt_sz) { add_v(w); na++; }
                if ((int)sel.size() < old_sz) {
                    for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                    for (int u : drop) add_v(u);
                }
            }
        }

        double T0 = scale * (0.25 + 0.35 * (r % 5));
        double T1 = 0.0001 * scale;
        double lrat = log(T1 / T0);
        double lbest = -1e300;
        vector<int> lbest_sel;

        int n_hit = 0;
        for (int st = 0; st < n_steps; ++st) {
            double T = T0 * exp(lrat * st / (double)n_steps);
            double old_sc = score_fn(raw, (int)sel.size());
            int mv = (int)(rng() % 20);
            if (mv < 4 && !sel.empty()) {
                // add or remove
                if ((int)sel.size() < tgt_sz || (mv < 2 && (int)sel.size() < 33)) {
                    int cands[N], nc = 0;
                    for (int u = 0; u < N; ++u) if (block_cnt[u] == 0) cands[nc++] = u;
                    if (nc > 0) {
                        int u = cands[rng() % nc];
                        double nw = score_fn(raw + 2.0 * phi[u] + a[0], (int)sel.size() + 1);
                        if (nw >= old_sc || u01(rng) < exp((nw - old_sc) / T)) add_v(u);
                    }
                } else {
                    int idx = (int)(rng() % sel.size());
                    int u = sel[idx];
                    double nw = score_fn(raw - 2.0 * (phi[u] - a[0]) - a[0], (int)sel.size() - 1);
                    if (nw >= old_sc || u01(rng) < exp((nw - old_sc) / T)) rem_idx(idx);
                }
            } else if (mv < 12 && !sel.empty()) {
                // 1-1 swap
                int idx = (int)(rng() % sel.size());
                int u = sel[idx];
                rem_idx(idx);
                int cands[N], nc = 0;
                for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u) cands[nc++] = w;
                if (nc == 0) { add_v(u); continue; }
                int v = cands[rng() % nc];
                double nw = score_fn(raw + 2.0 * phi[v] + a[0], (int)sel.size() + 1);
                if (nw >= old_sc || u01(rng) < exp((nw - old_sc) / T)) add_v(v);
                else add_v(u);
            } else if (mv < 17) {
                // Force-insert v kicking out <= 3 conflicts + greedy refill
                int v = (int)(rng() % N);
                if (block_cnt[v] == 0) {
                    double nw = score_fn(raw + 2.0 * phi[v] + a[0], (int)sel.size() + 1);
                    if (nw >= old_sc || u01(rng) < exp((nw - old_sc) / T)) add_v(v);
                    continue;
                }
                vector<int> conf;
                for (int i = (int)sel.size() - 1; i >= 0; --i) {
                    int u = sel[i];
                    if ((nb_mask[v][u >> 6] >> (u & 63)) & 1ULL) conf.push_back(i);
                }
                if (conf.size() > 3) continue;
                vector<int> drop;
                for (int idx : conf) { drop.push_back(sel[idx]); rem_idx(idx); }
                add_v(v);
                int na = 1;
                while ((int)sel.size() < tgt_sz) {
                    int bw = -1; double bd = -1e300;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.2 * T;
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw < 0) break;
                    add_v(bw); na++;
                }
                double nw = score_fn(raw, (int)sel.size());
                if (nw < old_sc && u01(rng) >= exp((nw - old_sc) / T)) {
                    for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                    for (int u : drop) add_v(u);
                }
            } else if (sel.size() >= 4) {
                // Ruin-and-recreate 3..5 verts
                int k = min((int)sel.size(), 3 + (int)(rng() % 3));
                vector<int> drop;
                for (int t = 0; t < k; ++t) {
                    int idx = (int)(rng() % sel.size());
                    drop.push_back(sel[idx]); rem_idx(idx);
                }
                int na = 0;
                while ((int)sel.size() < tgt_sz) {
                    int bw = -1; double bd = -1e300;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0];
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw < 0) break;
                    add_v(bw); na++;
                }
                double nw = score_fn(raw, (int)sel.size());
                if (nw < old_sc && u01(rng) >= exp((nw - old_sc) / T)) {
                    for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                    for (int u : drop) add_v(u);
                }
            }
            if ((int)sel.size() == tgt_sz) {
                n_hit++;
                if (raw > lbest + 1e-12) { lbest = raw; lbest_sel = sel; }
            }
        }
        if (lbest_sel.empty()) continue;
        // Exact verify
        int cnt[NO]; memset(cnt, 0, sizeof(cnt));
        for (int u : lbest_sel) for (int v : lbest_sel) {
            int o = pair_orb[u][v];
            if (o < 0) { cerr << "CONFLICT!\n"; return 2; }
            cnt[o]++;
        }
        double ex = 0; for (int i = 0; i < NO; ++i) ex += a[i] * cnt[i];
        vector<int> cv(cnt, cnt + NO);
        if (seen_vecs.insert(cv).second) saved.push_back({ex, cv});
        if (ex > gbest + 1e-12) { gbest = ex; gbest_sz = (int)lbest_sel.size(); gbest_sel = lbest_sel; }
    }
    sort(saved.begin(), saved.end(), [](const auto& x, const auto& y){ return x.first > y.first; });
    cout.precision(12);
    cout << "TGT " << tgt_sz << " GBEST " << gbest << " N_UNIQUE " << saved.size();
    if (!gbest_sel.empty()) {
        int cnt[NO]; memset(cnt, 0, sizeof(cnt));
        for (int u : gbest_sel) for (int v : gbest_sel) cnt[pair_orb[u][v]]++;
        cout << " CNT";
        for (int i = 0; i < NO; ++i) cout << " " << cnt[i];
    }
    cout << "\n";
    int n_out = min((int)saved.size(), 15);
    for (int i = 0; i < n_out; ++i) {
        cout << "TOP " << saved[i].first;
        for (int j = 0; j < NO; ++j) cout << " " << saved[i].second[j];
        cout << "\n";
    }
    return 0;
}
