// Ultra-high-intensity multi-threaded SA + Tabu + ILS + 2-for-k + Layer-Move
// + Guided-Ruin + Memetic/B3-Crossover + Path-Relinking counterexample hunter
// maximizing Q(I) = sum_{o=0}^{16} a[o] * n_o(I) over IS(C_7^3) of fixed size k.
// Tracks BOTH a_pure and a_w3w5 simultaneously with exact 0-conflict & long-double verification!
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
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

inline int pack_coord(int x, int y, int z) { return x*49 + y*7 + z; }
inline bool is_adj(int u, int v) {
    return ((nb_mask[u][v >> 6] >> (v & 63)) & 1ULL) != 0;
}

vector<int> random_b3_transform(const vector<int>& s, mt19937_64& rng) {
    int perm[3] = {0, 1, 2};
    shuffle(perm, perm + 3, rng);
    int sgn[3] = {(rng() & 1) ? 1 : -1, (rng() & 1) ? 1 : -1, (rng() & 1) ? 1 : -1};
    int sh[3] = {(int)(rng() % 7), (int)(rng() % 7), (int)(rng() % 7)};
    vector<int> out;
    out.reserve(s.size());
    for (int v : s) {
        int c[3] = {coords[v][0], coords[v][1], coords[v][2]};
        int x = ((sgn[0] * c[perm[0]] + sh[0]) % 7 + 7) % 7;
        int y = ((sgn[1] * c[perm[1]] + sh[1]) % 7 + 7) % 7;
        int z = ((sgn[2] * c[perm[2]] + sh[2]) % 7 + 7) % 7;
        out.push_back(pack_coord(x, y, z));
    }
    return out;
}

double a_pure[NO], a_w3w5[NO];
bool has_w3w5 = false;

bool verify_exact(const vector<int>& s, array<int, NO>& cnt, long double& vp, long double& vw) {
    int k = (int)s.size();
    for (int i = 0; i < k; ++i) {
        if (s[i] < 0 || s[i] >= N) return false;
        for (int j = i + 1; j < k; ++j)
            if (s[i] == s[j] || is_adj(s[i], s[j])) return false;
    }
    cnt.fill(0);
    for (int u : s) for (int v : s) {
        int o = pair_orb[u][v];
        if (o < 0) return false;
        cnt[o]++;
    }
    vp = 0.0L; vw = 0.0L;
    for (int o = 0; o < NO; ++o) {
        vp += (long double)a_pure[o] * (long double)cnt[o];
        if (has_w3w5) vw += (long double)a_w3w5[o] * (long double)cnt[o];
    }
    return true;
}

struct Sol {
    double val_opt;
    double val_p;
    double val_w;
    int sz;
    array<int, NO> cnt;
    vector<int> verts;
};

int main(int argc, char** argv) {
    init_graph();
    if (argc < 5) {
        cerr << "Usage: break_26_31 <k> <n_restarts> <n_steps> <n_threads> [mode:0=pure,1=w3w5] [seed] [seed_file] [out_top]\n";
        return 1;
    }
    int tgt_k = atoi(argv[1]);
    int n_restarts = atoi(argv[2]);
    int n_steps = atoi(argv[3]);
    int n_threads = atoi(argv[4]);
    int obj_mode = (argc >= 6) ? atoi(argv[5]) : 0;
    uint64_t base_seed = (argc >= 7) ? strtoull(argv[6], nullptr, 10) : 20261222ULL;
    string seed_file = (argc >= 8) ? string(argv[7]) : "-";
    int out_top = (argc >= 9) ? atoi(argv[8]) : 15;

    for (int i = 0; i < NO; ++i) if (!(cin >> a_pure[i])) return 1;
    has_w3w5 = true;
    for (int i = 0; i < NO; ++i) if (!(cin >> a_w3w5[i])) { has_w3w5 = false; break; }
    if (obj_mode == 1 && !has_w3w5) obj_mode = 0;

    double a[NO];
    for (int i = 0; i < NO; ++i) a[i] = (obj_mode == 1) ? a_w3w5[i] : a_pure[i];

    vector<vector<int>> seeds;
    if (seed_file != "-" && !seed_file.empty()) {
        ifstream fin(seed_file);
        string line;
        while (getline(fin, line)) {
            istringstream iss(line);
            int k; if (!(iss >> k)) continue;
            vector<int> sv;
            for (int i = 0; i < k; ++i) { int v; if (iss >> v) sv.push_back(v); }
            if ((int)sv.size() == k) {
                bool ok = true;
                for (int i = 0; i < k && ok; ++i)
                    for (int j = i + 1; j < k && ok; ++j)
                        if (is_adj(sv[i], sv[j])) ok = false;
                if (ok) seeds.push_back(sv);
            }
        }
    }

    double scale = 1e-12;
    for (int i = 0; i < NO; ++i) scale = max(scale, fabs(a[i]));

    auto t0 = chrono::steady_clock::now();
    mutex pool_mtx;
    vector<Sol> elites;
    set<array<int, NO>> seen_vecs;
    atomic<int> next_r{0};
    atomic<bool> found_ce{false};
    double gbest_p = -1e300, gbest_w = -1e300;
    vector<int> gbest_p_v, gbest_w_v;
    array<int, NO> gbest_p_c{}, gbest_w_c{};

    auto register_sol = [&](const vector<int>& s) {
        if ((int)s.size() != tgt_k) return;
        array<int, NO> cnt;
        long double vp, vw;
        if (!verify_exact(s, cnt, vp, vw)) {
            cerr << "FATAL CONFLICT!\n";
            exit(2);
        }
        double dp = (double)vp, dw = (double)vw;
        double dopt = (obj_mode == 1) ? dw : dp;
        lock_guard<mutex> lk(pool_mtx);
        if (dp > gbest_p + 1e-13) { gbest_p = dp; gbest_p_v = s; gbest_p_c = cnt; }
        if (has_w3w5 && dw > gbest_w + 1e-13) { gbest_w = dw; gbest_w_v = s; gbest_w_c = cnt; }
        if (vp > 1e-9L || (has_w3w5 && vw > 1e-9L)) {
            found_ce.store(true);
            cout << "!!! COUNTEREXAMPLE FOUND !!! k=" << tgt_k
                 << " pure=" << setprecision(15) << (double)vp
                 << " w3w5=" << (double)vw << "\nVERTS";
            for (int u : s) cout << " " << u;
            cout << "\nCNT";
            for (int o = 0; o < NO; ++o) cout << " " << cnt[o];
            cout << "\n" << flush;
        }
        if (seen_vecs.insert(cnt).second) {
            elites.push_back({dopt, dp, dw, tgt_k, cnt, s});
            sort(elites.begin(), elites.end(), [](const Sol& x, const Sol& y){ return x.val_opt > y.val_opt; });
            if (elites.size() > 64) elites.resize(64);
        }
    };

    auto worker = [&](int tid) {
        mt19937_64 rng(base_seed + 1000003ULL * (uint64_t)(tid + 1));
        uniform_real_distribution<double> u01(0.0, 1.0);
        int block_cnt[N];
        double phi[N];
        int tabu_until[N];
        vector<int> sel;
        sel.reserve(40);

        auto add_v = [&](int u) {
            sel.push_back(u);
            for (int j = 0; j < 27; ++j) block_cnt[nb_list[u][j]]++;
            for (int w = 0; w < N; ++w) { int o = pair_orb[w][u]; if (o >= 0) phi[w] += a[o]; }
        };
        auto rem_idx = [&](int idx) {
            int u = sel[idx];
            sel[idx] = sel.back(); sel.pop_back();
            for (int j = 0; j < 27; ++j) block_cnt[nb_list[u][j]]--;
            for (int w = 0; w < N; ++w) { int o = pair_orb[w][u]; if (o >= 0) phi[w] -= a[o]; }
        };
        auto recompute_raw = [&]() -> double {
            double r = 0.0;
            for (int u : sel) r += phi[u];
            return r;
        };
        auto size_pen = [&](int sz) -> double {
            int diff = abs(sz - tgt_k);
            return diff == 0 ? 0.0 : 2.8 * scale * (double)diff;
        };

        auto pump_to_k = [&](int max_tries, double& raw) {
            for (int t = 0; t < max_tries && (int)sel.size() < tgt_k; ++t) {
                int v = (int)(rng() % N);
                if (block_cnt[v] == 0) {
                    raw += 2.0 * phi[v] + a[0]; add_v(v); continue;
                }
                int conf[16], nc = 0;
                for (int i = (int)sel.size() - 1; i >= 0; --i) {
                    if (is_adj(v, sel[i])) {
                        if (nc < 2) conf[nc++] = i;
                        else { nc = 99; break; }
                    }
                }
                if (nc > 2) continue;
                int old_sz = (int)sel.size();
                int drop[2];
                for (int i = 0; i < nc; ++i) {
                    int u = sel[conf[i]]; drop[i] = u;
                    rem_idx(conf[i]); raw -= 2.0 * phi[u] + a[0];
                }
                raw += 2.0 * phi[v] + a[0]; add_v(v);
                int na = 1;
                while ((int)sel.size() < tgt_k) {
                    int bw = -1; double bd = -1e300;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.35 * scale;
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw < 0) break;
                    raw += 2.0 * phi[bw] + a[0]; add_v(bw); na++;
                }
                if ((int)sel.size() < old_sz) {
                    for (int q = 0; q < na; ++q) {
                        int u = sel.back(); rem_idx((int)sel.size() - 1); raw -= 2.0 * phi[u] + a[0];
                    }
                    for (int i = 0; i < nc; ++i) {
                        raw += 2.0 * phi[drop[i]] + a[0]; add_v(drop[i]);
                    }
                }
            }
        };

        auto do_add = [&](int u, double& raw) { raw += 2.0 * phi[u] + a[0]; add_v(u); };
        auto do_rem = [&](int idx, double& raw) { int u = sel[idx]; rem_idx(idx); raw -= 2.0 * phi[u] + a[0]; };

        while (true) {
            int r = next_r.fetch_add(1);
            if (r >= n_restarts) break;

            memset(block_cnt, 0, sizeof(block_cnt));
            memset(phi, 0, sizeof(phi));
            memset(tabu_until, 0, sizeof(tabu_until));
            sel.clear();
            double raw = 0.0;

            vector<vector<int>> local_elites;
            if (r % 5 == 0 || r % 5 == 4) {
                lock_guard<mutex> lk(pool_mtx);
                int ne = min((int)elites.size(), 16);
                for (int i = 0; i < ne; ++i) local_elites.push_back(elites[i].verts);
            }

            int mode = r % 7;
            if (!seeds.empty() && (mode == 0 || mode == 3)) {
                const auto& base = seeds[rng() % seeds.size()];
                vector<int> ts = (rng() % 3 == 0) ? base : random_b3_transform(base, rng);
                shuffle(ts.begin(), ts.end(), rng);
                for (int v : ts) if (block_cnt[v] == 0 && (int)sel.size() < tgt_k) do_add(v, raw);
                int kk = min((int)sel.size(), (r < (int)seeds.size()) ? 0 : (2 + (int)(rng() % 7)));
                for (int t = 0; t < kk; ++t) do_rem((int)(rng() % sel.size()), raw);
                int ord[N]; iota(ord, ord + N, 0); shuffle(ord, ord + N, rng);
                for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < tgt_k) do_add(v, raw);
            } else if (local_elites.size() >= 2 && (mode == 4 || mode == 5)) {
                // Memetic B3 crossover or path relinking init
                const auto& e1 = local_elites[rng() % local_elites.size()];
                vector<int> e2 = random_b3_transform(local_elites[rng() % local_elites.size()], rng);
                double p_keep = 0.45 + 0.3 * u01(rng);
                for (int v : e1) if (u01(rng) < p_keep && block_cnt[v] == 0 && (int)sel.size() < tgt_k) do_add(v, raw);
                shuffle(e2.begin(), e2.end(), rng);
                for (int v : e2) if (block_cnt[v] == 0 && (int)sel.size() < tgt_k) do_add(v, raw);
                int ord[N]; iota(ord, ord + N, 0); shuffle(ord, ord + N, rng);
                for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < tgt_k) do_add(v, raw);
            } else if (mode == 1) {
                // Objective-biased greedy
                do_add((int)(rng() % N), raw);
                while ((int)sel.size() < tgt_k) {
                    int bw = -1; double bd = -1e300;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.45 * scale;
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw < 0) break;
                    do_add(bw, raw);
                }
            } else if (mode == 2) {
                // Quasi-lattice linear form start
                int c0 = 1 + (int)(rng() % 6), c1 = 1 + (int)(rng() % 6), c2 = 1 + (int)(rng() % 6);
                int off = (int)(rng() % 7);
                vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
                sort(ord.begin(), ord.end(), [&](int u, int v){
                    int hu = (c0*coords[u][0] + c1*coords[u][1] + c2*coords[u][2] + off) % 7;
                    int hv = (c0*coords[v][0] + c1*coords[v][1] + c2*coords[v][2] + off) % 7;
                    return (hu != hv) ? (hu < hv) : (u < v);
                });
                for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < tgt_k) do_add(v, raw);
            } else {
                int ord[N]; iota(ord, ord + N, 0); shuffle(ord, ord + N, rng);
                for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < tgt_k) do_add(v, raw);
            }

            if ((int)sel.size() < tgt_k && tgt_k >= 26) pump_to_k(4000, raw);

            double T0 = scale * (0.10 + 0.35 * (r % 6));
            double T1 = 0.000015 * scale;
            double lrat = log(T1 / T0);
            int cycle = max(1, n_steps / 5);
            int tabu_len = 10 + (r % 17);
            double lbest = -1e300;
            vector<int> lbest_sel;
            if ((int)sel.size() == tgt_k) { lbest = raw; lbest_sel = sel; }

            for (int st = 0; st < n_steps; ++st) {
                int cst = st % cycle;
                double T = T0 * exp(lrat * cst / (double)cycle);
                if (cst == 0 && st > 0 && !lbest_sel.empty()) {
                    while (!sel.empty()) do_rem((int)sel.size() - 1, raw);
                    for (int u : lbest_sel) do_add(u, raw);
                    // Guided or layer kick!
                    if ((rng() % 3) == 0) {
                        int ax = (int)(rng() % 3), lay = (int)(rng() % 7);
                        for (int i = (int)sel.size() - 1; i >= 0; --i)
                            if (coords[sel[i]][ax] == lay) do_rem(i, raw);
                    } else {
                        int kk = min((int)sel.size(), 2 + (int)(rng() % 6));
                        for (int t = 0; t < kk; ++t) do_rem((int)(rng() % sel.size()), raw);
                    }
                    int ord[N], nc = 0;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) ord[nc++] = w;
                    shuffle(ord, ord + nc, rng);
                    for (int i = 0; i < nc && (int)sel.size() < tgt_k; ++i)
                        if (block_cnt[ord[i]] == 0) do_add(ord[i], raw);
                    if ((int)sel.size() < tgt_k && tgt_k >= 26) pump_to_k(800, raw);
                    continue;
                }

                double old_sc = raw - size_pen((int)sel.size());
                int mv = (int)(rng() % 40);
                if (mv < 10 && !sel.empty()) {
                    // Random 1-1 swap
                    int idx = (int)(rng() % sel.size());
                    int u = sel[idx];
                    do_rem(idx, raw);
                    int cands[N], nc = 0;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u) cands[nc++] = w;
                    if (nc == 0) { do_add(u, raw); continue; }
                    int v = cands[rng() % nc];
                    double nw = (raw + 2.0 * phi[v] + a[0]) - size_pen((int)sel.size() + 1);
                    if (nw >= old_sc || (st >= tabu_until[v] && u01(rng) < exp((nw - old_sc) / T))) {
                        do_add(v, raw); tabu_until[u] = st + tabu_len;
                    } else do_add(u, raw);
                } else if (mv < 16 && !sel.empty()) {
                    // Best guided 1-1 swap
                    int idx = (int)(rng() % sel.size());
                    int u = sel[idx];
                    do_rem(idx, raw);
                    int bw = -1; double bsc = -1e300;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u && st >= tabu_until[w]) {
                        double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.12 * T;
                        if (sc > bsc) { bsc = sc; bw = w; }
                    }
                    if (bw >= 0) {
                        double nw = (raw + 2.0 * phi[bw] + a[0]) - size_pen((int)sel.size() + 1);
                        if (nw >= old_sc || u01(rng) < exp((nw - old_sc) / T)) {
                            do_add(bw, raw); tabu_until[u] = st + tabu_len;
                        } else do_add(u, raw);
                    } else do_add(u, raw);
                } else if (mv < 25) {
                    // 1-for-k (k <= 4) force-insert + greedy refill
                    int v = (int)(rng() % N);
                    if (block_cnt[v] == 0) {
                        if ((int)sel.size() < tgt_k) {
                            double nw = (raw + 2.0 * phi[v] + a[0]) - size_pen((int)sel.size() + 1);
                            if (nw >= old_sc || u01(rng) < exp((nw - old_sc) / T)) do_add(v, raw);
                        }
                        continue;
                    }
                    int conf[8], nc = 0;
                    for (int i = (int)sel.size() - 1; i >= 0; --i) {
                        if (is_adj(v, sel[i])) {
                            if (nc < 4) conf[nc++] = i;
                            else { nc = 99; break; }
                        }
                    }
                    if (nc > 4) continue;
                    int drop[4];
                    for (int i = 0; i < nc; ++i) { drop[i] = sel[conf[i]]; do_rem(conf[i], raw); }
                    do_add(v, raw);
                    int na = 1;
                    while ((int)sel.size() < tgt_k) {
                        int bw = -1; double bd = -1e300;
                        for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                            double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.1 * T;
                            if (sc > bd) { bd = sc; bw = w; }
                        }
                        if (bw < 0) break;
                        do_add(bw, raw); na++;
                    }
                    double nw = raw - size_pen((int)sel.size());
                    if (nw < old_sc && (st < tabu_until[v] || u01(rng) >= exp((nw - old_sc) / T))) {
                        for (int t = 0; t < na; ++t) do_rem((int)sel.size() - 1, raw);
                        for (int i = 0; i < nc; ++i) do_add(drop[i], raw);
                    } else {
                        for (int i = 0; i < nc; ++i) tabu_until[drop[i]] = st + tabu_len;
                    }
                } else if (mv < 32) {
                    // 2-for-k simultaneous non-adjacent pair insert
                    int v1 = (int)(rng() % N), v2 = (int)(rng() % N);
                    if (v1 == v2 || is_adj(v1, v2)) continue;
                    int conf[10], nc = 0;
                    for (int i = (int)sel.size() - 1; i >= 0; --i) {
                        int u = sel[i];
                        if (is_adj(v1, u) || is_adj(v2, u)) {
                            if (nc < 5) conf[nc++] = i;
                            else { nc = 99; break; }
                        }
                    }
                    if (nc > 5) continue;
                    int drop[5];
                    for (int i = 0; i < nc; ++i) { drop[i] = sel[conf[i]]; do_rem(conf[i], raw); }
                    int na = 0;
                    if (block_cnt[v1] == 0 && (int)sel.size() < tgt_k) { do_add(v1, raw); na++; }
                    if (block_cnt[v2] == 0 && (int)sel.size() < tgt_k) { do_add(v2, raw); na++; }
                    while ((int)sel.size() < tgt_k) {
                        int bw = -1; double bd = -1e300;
                        for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                            double sc = 2.0 * phi[w] + a[0];
                            if (sc > bd) { bd = sc; bw = w; }
                        }
                        if (bw < 0) break;
                        do_add(bw, raw); na++;
                    }
                    double nw = raw - size_pen((int)sel.size());
                    if (nw < old_sc && u01(rng) >= exp((nw - old_sc) / T)) {
                        for (int t = 0; t < na; ++t) do_rem((int)sel.size() - 1, raw);
                        for (int i = 0; i < nc; ++i) do_add(drop[i], raw);
                    }
                } else if (mv < 36 && sel.size() >= 6) {
                    // Guided ruin-and-recreate: drop worst-scoring 2..5 vertices + refill
                    int kdrop = min((int)sel.size(), 2 + (int)(rng() % 4));
                    int drop[6];
                    for (int t = 0; t < kdrop; ++t) {
                        int bi = (int)(rng() % sel.size()); double bsc = 1e300;
                        for (int i = 0; i < (int)sel.size(); ++i) {
                            int u = sel[i];
                            double sc = 2.0 * (phi[u] - a[0]) + a[0] + (u01(rng) - 0.5) * 0.5 * scale;
                            if (sc < bsc) { bsc = sc; bi = i; }
                        }
                        drop[t] = sel[bi]; do_rem(bi, raw);
                    }
                    int na = 0;
                    while ((int)sel.size() < tgt_k) {
                        int bw = -1; double bd = -1e300;
                        for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                            double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.25 * T;
                            if (sc > bd) { bd = sc; bw = w; }
                        }
                        if (bw < 0) break;
                        do_add(bw, raw); na++;
                    }
                    double nw = raw - size_pen((int)sel.size());
                    if (nw < old_sc && u01(rng) >= exp((nw - old_sc) / T)) {
                        for (int t = 0; t < na; ++t) do_rem((int)sel.size() - 1, raw);
                        for (int t = 0; t < kdrop; ++t) do_add(drop[t], raw);
                    }
                } else if (sel.size() >= 6) {
                    // Layer rebuild move: drop all vertices in one layer (ax, lay) and refill
                    int ax = (int)(rng() % 3), lay = (int)(rng() % 7);
                    vector<int> drop;
                    for (int i = (int)sel.size() - 1; i >= 0; --i)
                        if (coords[sel[i]][ax] == lay) { drop.push_back(sel[i]); do_rem(i, raw); }
                    if (drop.empty()) continue;
                    int na = 0;
                    while ((int)sel.size() < tgt_k) {
                        int bw = -1; double bd = -1e300;
                        for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                            double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.3 * T;
                            if (sc > bd) { bd = sc; bw = w; }
                        }
                        if (bw < 0) break;
                        do_add(bw, raw); na++;
                    }
                    double nw = raw - size_pen((int)sel.size());
                    if (nw < old_sc && u01(rng) >= exp((nw - old_sc) / T)) {
                        for (int t = 0; t < na; ++t) do_rem((int)sel.size() - 1, raw);
                        for (int u : drop) do_add(u, raw);
                    }
                }

                if ((int)sel.size() == tgt_k && raw > lbest + 1e-12) {
                    lbest = raw; lbest_sel = sel;
                }
            }

            if (lbest_sel.empty()) continue;
            // Exhaustive local polish: exact 1-1, exact 1-for-k (k<=3), plus top-candidate 2-2 swap!
            while (!sel.empty()) do_rem((int)sel.size() - 1, raw);
            for (int u : lbest_sel) do_add(u, raw);
            raw = recompute_raw();
            bool imp = true; int pit = 0;
            while (imp && pit++ < 150) {
                imp = false;
                // 1-1 exact
                for (int i = 0; i < (int)sel.size(); ++i) {
                    int u = sel[i]; double old = raw; do_rem(i, raw);
                    int bw = -1; double bd = 1e-11;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u) {
                        double d = raw + 2.0 * phi[w] + a[0] - old;
                        if (d > bd) { bd = d; bw = w; }
                    }
                    if (bw >= 0) { do_add(bw, raw); imp = true; break; }
                    do_add(u, raw);
                }
                if (imp) continue;
                // 1-for-k (k<=3)
                for (int v = 0; v < N; ++v) {
                    if (block_cnt[v] == 0) continue;
                    int conf[8], nc = 0;
                    for (int i = (int)sel.size() - 1; i >= 0; --i) {
                        if (is_adj(v, sel[i])) {
                            if (nc < 3) conf[nc++] = i;
                            else { nc = 99; break; }
                        }
                    }
                    if (nc > 3) continue;
                    double old = raw;
                    int drop[3];
                    for (int i = 0; i < nc; ++i) { drop[i] = sel[conf[i]]; do_rem(conf[i], raw); }
                    do_add(v, raw);
                    int na = 1;
                    while ((int)sel.size() < tgt_k) {
                        int bw = -1; double bd = -1e300;
                        for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                            double sc = 2.0 * phi[w] + a[0];
                            if (sc > bd) { bd = sc; bw = w; }
                        }
                        if (bw < 0) break;
                        do_add(bw, raw); na++;
                    }
                    if ((int)sel.size() == tgt_k && raw > old + 1e-11) { imp = true; break; }
                    for (int t = 0; t < na; ++t) do_rem((int)sel.size() - 1, raw);
                    for (int i = 0; i < nc; ++i) do_add(drop[i], raw);
                }
                if (imp) continue;
                // Exact 2-2 swap checking all pairs (i, j) in sel vs top-24 free vertices
                int sz = (int)sel.size();
                for (int i = 0; i < sz && !imp; ++i) {
                    for (int j = i + 1; j < sz && !imp; ++j) {
                        double old = raw;
                        int u1 = sel[i], u2 = sel[j];
                        do_rem(j, raw); do_rem(i, raw);
                        pair<double, int> cands[N]; int nc = 0;
                        for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u1 && w != u2)
                            cands[nc++] = {2.0 * phi[w] + a[0], w};
                        int topm = min(nc, 20);
                        if (topm >= 2) {
                            partial_sort(cands, cands + topm, cands + nc, [](auto& x, auto& y){ return x.first > y.first; });
                            double best_d = 1e-11; int bw1 = -1, bw2 = -1;
                            for (int p = 0; p < topm; ++p) {
                                int w1 = cands[p].second; double g1 = cands[p].first;
                                for (int q = p + 1; q < topm; ++q) {
                                    int w2 = cands[q].second;
                                    int o12 = pair_orb[w1][w2];
                                    if (o12 < 0) continue;
                                    double nw = raw + g1 + cands[q].first + 2.0 * a[o12];
                                    if (nw - old > best_d) { best_d = nw - old; bw1 = w1; bw2 = w2; }
                                }
                            }
                            if (bw1 >= 0) {
                                do_add(bw1, raw); do_add(bw2, raw); imp = true; break;
                            }
                        }
                        do_add(u1, raw); do_add(u2, raw);
                    }
                }
            }
            register_sol(sel);
        }
    };

    vector<thread> threads;
    for (int t = 0; t < n_threads; ++t) threads.emplace_back(worker, t);
    for (auto& th : threads) th.join();

    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << setprecision(15);
    cout << "DONE k=" << tgt_k << " mode=" << obj_mode << " restarts=" << n_restarts
         << " steps=" << n_steps << " dt=" << fixed << setprecision(2) << dt << "s"
         << " found_ce=" << (found_ce.load() ? "YES" : "NO")
         << " n_uniq=" << seen_vecs.size() << "\n";
    cout << setprecision(15);
    if (!gbest_p_v.empty()) {
        cout << "BEST_PURE " << gbest_p << " CNT";
        for (int o = 0; o < NO; ++o) cout << " " << gbest_p_c[o];
        cout << "\nVERTS_PURE";
        for (int u : gbest_p_v) cout << " " << u;
        cout << "\n";
    }
    if (has_w3w5 && !gbest_w_v.empty()) {
        cout << "BEST_W3W5 " << gbest_w << " CNT";
        for (int o = 0; o < NO; ++o) cout << " " << gbest_w_c[o];
        cout << "\nVERTS_W3W5";
        for (int u : gbest_w_v) cout << " " << u;
        cout << "\n";
    }
    int n_out = min((int)elites.size(), out_top);
    for (int i = 0; i < n_out; ++i) {
        cout << "TOP " << elites[i].val_p << " " << elites[i].val_w << " CNT";
        for (int o = 0; o < NO; ++o) cout << " " << elites[i].cnt[o];
        cout << "\n";
    }
    return 0;
}
