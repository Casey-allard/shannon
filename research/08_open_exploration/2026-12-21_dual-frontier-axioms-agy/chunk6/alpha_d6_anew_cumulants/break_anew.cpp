// High-power multi-strategy SA + Tabu + ILS + 2-for-k + Memetic/Symmetry Relinking
// maximizing x^T A x = sum_o a[o] * n_o(I) over nonempty I in IS(C_7^3).
// Supports exact fixed-size sweeps, unconstrained mode, and optional seed vertex sets.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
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

inline bool is_adj(int u, int v) {
    return ((nb_mask[u][v >> 6] >> (v & 63)) & 1ULL) != 0;
}

struct Sol {
    double val;
    int sz;
    array<int, NO> cnt;
    vector<int> verts;
};

int main(int argc, char** argv) {
    init_graph();
    int min_sz = (argc >= 2) ? atoi(argv[1]) : 1;
    int max_sz = (argc >= 3) ? atoi(argv[2]) : 33;
    int n_restarts = (argc >= 4) ? atoi(argv[3]) : 240;
    int n_steps = (argc >= 5) ? atoi(argv[4]) : 160000;
    uint64_t seed = (argc >= 6) ? strtoull(argv[5], nullptr, 10) : 20261222ULL;
    string seed_file = (argc >= 7) ? string(argv[6]) : "";
    int out_limit = (argc >= 8) ? atoi(argv[7]) : 40;
    double pen_under = (argc >= 9) ? atof(argv[8]) : 2.5;
    mt19937_64 rng(seed);

    double a[NO];
    for (int i = 0; i < NO; ++i) if (!(cin >> a[i])) return 1;

    vector<vector<int>> seeds;
    if (!seed_file.empty() && seed_file != "-") {
        ifstream fin(seed_file);
        string line;
        while (getline(fin, line)) {
            istringstream iss(line);
            int k; if (!(iss >> k)) continue;
            vector<int> sv;
            for (int i = 0; i < k; ++i) {
                int v; if (iss >> v) sv.push_back(v);
            }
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
    bool fixed_sz = (min_sz == max_sz);
    int tgt_sz = fixed_sz ? min_sz : -1;

    auto size_pen = [&](int sz) -> double {
        if (sz < min_sz) return pen_under * scale * (double)(min_sz - sz);
        if (sz > max_sz) return pen_under * scale * (double)(sz - max_sz);
        return 0.0;
    };

    double gbest = -1e300;
    int gbest_sz = -1;
    vector<int> gbest_sel;
    set<array<int, NO>> seen_vecs;
    vector<Sol> saved;
    vector<vector<int>> elites;
    uniform_real_distribution<double> u01(0.0, 1.0);

    // Precompute exact orbits for pair-guided moves
    vector<int> pos_orbs;
    for (int o = 1; o < NO; ++o) if (a[o] > 0.0) pos_orbs.push_back(o);
    if (pos_orbs.empty()) pos_orbs.push_back(1);

    // Reusable state arrays
    int block_cnt[N];
    double phi[N];
    int tabu_until[N];
    vector<int> sel;
    sel.reserve(40);

    auto eval_exact = [&](const vector<int>& s, array<int, NO>& cnt) -> double {
        cnt.fill(0);
        for (int u : s) for (int v : s) {
            int o = pair_orb[u][v];
            if (o < 0) return -1e300;
            cnt[o]++;
        }
        double ex = 0.0;
        for (int i = 0; i < NO; ++i) ex += a[i] * cnt[i];
        return ex;
    };

    auto pump_up_to = [&](int target, int max_tries, auto& add_v, auto& rem_idx, double& raw) {
        (void)raw;
        for (int st = 0; st < max_tries && (int)sel.size() < target; ++st) {
            int v = (int)(rng() % N);
            if (block_cnt[v] == 0) { add_v(v); continue; }
            int conf[16], nc = 0;
            for (int i = (int)sel.size() - 1; i >= 0; --i) {
                if (is_adj(v, sel[i])) {
                    if (nc < 16) conf[nc++] = i;
                    else { nc = 99; break; }
                }
            }
            if (nc > 2) continue;
            int old_sz = (int)sel.size();
            int drop[4];
            for (int i = 0; i < nc; ++i) { drop[i] = sel[conf[i]]; rem_idx(conf[i]); }
            add_v(v);
            int na = 1;
            int ord[N]; int no_c = 0;
            for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) ord[no_c++] = w;
            if (rng() & 1) {
                shuffle(ord, ord + no_c, rng);
                for (int i = 0; i < no_c && (int)sel.size() < target; ++i)
                    if (block_cnt[ord[i]] == 0) { add_v(ord[i]); na++; }
            } else {
                while ((int)sel.size() < target) {
                    int bw = -1; double bd = -1e300;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.25 * scale;
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw < 0) break;
                    add_v(bw); na++;
                }
            }
            if ((int)sel.size() < old_sz) {
                for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                for (int i = 0; i < nc; ++i) add_v(drop[i]);
            }
        }
    };

    for (int r = 0; r < n_restarts; ++r) {
        memset(block_cnt, 0, sizeof(block_cnt));
        memset(phi, 0, sizeof(phi));
        memset(tabu_until, 0, sizeof(tabu_until));
        sel.clear();
        double raw = 0.0;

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
        auto score_fn = [&](double rw, int sz) -> double {
            return rw - size_pen(sz);
        };

        // Diverse initializations including seed transforms and elite crossover
        int init_mode = r % 6;
        if (!seeds.empty() && (init_mode == 0 || init_mode == 3)) {
            const auto& base = seeds[rng() % seeds.size()];
            vector<int> ts = (rng() % 4 == 0) ? base : random_b3_transform(base, rng);
            shuffle(ts.begin(), ts.end(), rng);
            for (int v : ts) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
            // Random kick of 3..8 vertices for diversity
            if (r >= (int)seeds.size()) {
                int kk = min((int)sel.size(), 3 + (int)(rng() % 6));
                for (int t = 0; t < kk; ++t) rem_idx((int)(rng() % sel.size()));
            }
            if ((int)sel.size() < max_sz) {
                vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
                shuffle(ord.begin(), ord.end(), rng);
                for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
            }
        } else if (elites.size() >= 2 && init_mode == 5) {
            // Memetic crossover: take random half of elite1, merge transformed elite2, refill
            const auto& e1 = elites[rng() % elites.size()];
            vector<int> e2 = random_b3_transform(elites[rng() % elites.size()], rng);
            for (int v : e1) if (u01(rng) < 0.6 && block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
            shuffle(e2.begin(), e2.end(), rng);
            for (int v : e2) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
            vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
            shuffle(ord.begin(), ord.end(), rng);
            for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
        } else if (init_mode == 1) {
            // Objective-biased greedy starting from random vertex
            add_v((int)(rng() % N));
            while ((int)sel.size() < max_sz) {
                int bw = -1; double bd = -1e300;
                for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                    double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.5 * scale;
                    if (sc > bd) { bd = sc; bw = w; }
                }
                if (bw < 0) break;
                add_v(bw);
            }
        } else if (init_mode == 2) {
            // Quasi-lattice linear form start (often hits size 27..33 structured codes!)
            int c0 = 1 + (int)(rng() % 6), c1 = 1 + (int)(rng() % 6), c2 = 1 + (int)(rng() % 6);
            int off = (int)(rng() % 7);
            vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
            sort(ord.begin(), ord.end(), [&](int u, int v){
                int hu = (c0*coords[u][0] + c1*coords[u][1] + c2*coords[u][2] + off) % 7;
                int hv = (c0*coords[v][0] + c1*coords[v][1] + c2*coords[v][2] + off) % 7;
                if (hu != hv) return hu < hv;
                return u < v;
            });
            for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
        } else {
            // Random greedy maximal
            vector<int> ord(N); iota(ord.begin(), ord.end(), 0);
            shuffle(ord.begin(), ord.end(), rng);
            for (int v : ord) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
        }

        if ((int)sel.size() < min_sz && min_sz >= 28) {
            pump_up_to(min_sz, 3000, add_v, rem_idx, raw);
        }
        // Trim if above max_sz
        while ((int)sel.size() > max_sz) {
            int bi = 0; double bd = -1e300;
            for (int i = 0; i < (int)sel.size(); ++i) {
                int u = sel[i];
                double d = -2.0 * (phi[u] - a[0]) - a[0];
                if (d > bd) { bd = d; bi = i; }
            }
            rem_idx(bi);
        }

        double T0 = scale * (0.15 + 0.45 * (r % 6));
        double T1 = 0.00003 * scale;
        double lrat = log(T1 / T0);
        double lbest = -1e300;
        vector<int> lbest_sel;

        if ((int)sel.size() >= min_sz && (int)sel.size() <= max_sz) {
            lbest = raw; lbest_sel = sel;
        }

        int cycle = max(1, n_steps / 4);
        int tabu_len = 12 + (r % 15);
        for (int st = 0; st < n_steps; ++st) {
            int cst = st % cycle;
            double T = T0 * exp(lrat * cst / (double)cycle);
            if (cst == 0 && st > 0 && !lbest_sel.empty()) {
                // ILS kick from lbest_sel (or occasionally crossover with an elite)
                while (!sel.empty()) rem_idx((int)sel.size() - 1);
                if (!elites.empty() && (rng() % 5 == 0)) {
                    vector<int> e2 = random_b3_transform(elites[rng() % elites.size()], rng);
                    for (int u : lbest_sel) if (u01(rng) < 0.72 && block_cnt[u] == 0) add_v(u);
                    shuffle(e2.begin(), e2.end(), rng);
                    for (int v : e2) if (block_cnt[v] == 0 && (int)sel.size() < max_sz) add_v(v);
                } else {
                    for (int u : lbest_sel) add_v(u);
                    int k = min((int)sel.size(), 3 + (int)(rng() % 7));
                    for (int t = 0; t < k; ++t) rem_idx((int)(rng() % sel.size()));
                }
                int ord[N]; int nc = 0;
                for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) ord[nc++] = w;
                shuffle(ord, ord + nc, rng);
                for (int i = 0; i < nc && (int)sel.size() < max_sz; ++i)
                    if (block_cnt[ord[i]] == 0) add_v(ord[i]);
                if ((int)sel.size() < min_sz && min_sz >= 28)
                    pump_up_to(min_sz, 500, add_v, rem_idx, raw);
                continue;
            }

            double old_sc = score_fn(raw, (int)sel.size());
            int mv = (int)(rng() % 32);
            if (mv < 4 && !sel.empty()) {
                // Add or remove
                bool try_add = ((int)sel.size() < min_sz) || (!fixed_sz && (int)sel.size() < max_sz && (mv < 2));
                if (try_add) {
                    int cands[N], nc = 0;
                    for (int u = 0; u < N; ++u) if (block_cnt[u] == 0) cands[nc++] = u;
                    if (nc > 0) {
                        int u = cands[rng() % nc];
                        double nw = score_fn(raw + 2.0 * phi[u] + a[0], (int)sel.size() + 1);
                        if (nw >= old_sc || (st >= tabu_until[u] && u01(rng) < exp((nw - old_sc) / T))) add_v(u);
                    }
                } else {
                    int idx = (int)(rng() % sel.size());
                    int u = sel[idx];
                    double nw = score_fn(raw - 2.0 * (phi[u] - a[0]) - a[0], (int)sel.size() - 1);
                    if (nw >= old_sc || u01(rng) < exp((nw - old_sc) / T)) {
                        rem_idx(idx); tabu_until[u] = st + tabu_len;
                    }
                }
            } else if (mv < 11 && !sel.empty()) {
                // Random 1-1 swap
                int idx = (int)(rng() % sel.size());
                int u = sel[idx];
                rem_idx(idx);
                int cands[N], nc = 0;
                for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u) cands[nc++] = w;
                if (nc == 0) { add_v(u); continue; }
                int v = cands[rng() % nc];
                double nw = score_fn(raw + 2.0 * phi[v] + a[0], (int)sel.size() + 1);
                if (nw >= old_sc || (st >= tabu_until[v] && u01(rng) < exp((nw - old_sc) / T))) {
                    add_v(v); tabu_until[u] = st + tabu_len;
                } else add_v(u);
            } else if (mv < 15 && !sel.empty()) {
                // Guided best 1-1 swap for random vertex u
                int idx = (int)(rng() % sel.size());
                int u = sel[idx];
                rem_idx(idx);
                int bw = -1; double bsc = -1e300;
                for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u && st >= tabu_until[w]) {
                    double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.15 * T;
                    if (sc > bsc) { bsc = sc; bw = w; }
                }
                if (bw >= 0) {
                    double nw = score_fn(raw + 2.0 * phi[bw] + a[0], (int)sel.size() + 1);
                    if (nw >= old_sc || u01(rng) < exp((nw - old_sc) / T)) {
                        add_v(bw); tabu_until[u] = st + tabu_len;
                    } else add_v(u);
                } else add_v(u);
            } else if (mv < 22) {
                // 1-for-k force-insert (k <= 4) + greedy refill
                int v = (int)(rng() % N);
                if (block_cnt[v] == 0) {
                    double nw = score_fn(raw + 2.0 * phi[v] + a[0], (int)sel.size() + 1);
                    if (nw >= old_sc || u01(rng) < exp((nw - old_sc) / T)) add_v(v);
                    continue;
                }
                int conf[16], nc = 0;
                for (int i = (int)sel.size() - 1; i >= 0; --i) {
                    if (is_adj(v, sel[i])) {
                        if (nc < 4) conf[nc++] = i;
                        else { nc = 99; break; }
                    }
                }
                if (nc > 4) continue;
                int drop[4];
                for (int i = 0; i < nc; ++i) { drop[i] = sel[conf[i]]; rem_idx(conf[i]); }
                add_v(v);
                int na = 1;
                int fill_tgt = fixed_sz ? tgt_sz : max_sz;
                while ((int)sel.size() < fill_tgt) {
                    int bw = -1;
                    double bd = ((int)sel.size() < min_sz) ? -1e300 : 0.0;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0] + (u01(rng) - 0.5) * 0.1 * T;
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw < 0) break;
                    add_v(bw); na++;
                }
                double nw = score_fn(raw, (int)sel.size());
                if (nw < old_sc && (st < tabu_until[v] || u01(rng) >= exp((nw - old_sc) / T))) {
                    for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                    for (int i = 0; i < nc; ++i) add_v(drop[i]);
                } else {
                    for (int i = 0; i < nc; ++i) tabu_until[drop[i]] = st + tabu_len;
                }
            } else if (mv < 27) {
                // 2-for-k simultaneous non-adjacent pair insert kicking out union of conflicts (<= 5)
                int v1 = (int)(rng() % N);
                int v2 = (int)(rng() % N);
                if (v1 == v2 || is_adj(v1, v2)) continue;
                int conf[16], nc = 0;
                for (int i = (int)sel.size() - 1; i >= 0; --i) {
                    int u = sel[i];
                    if (is_adj(v1, u) || is_adj(v2, u)) {
                        if (nc < 5) conf[nc++] = i;
                        else { nc = 99; break; }
                    }
                }
                if (nc > 5) continue;
                int drop[5];
                for (int i = 0; i < nc; ++i) { drop[i] = sel[conf[i]]; rem_idx(conf[i]); }
                int na = 0;
                if (block_cnt[v1] == 0) { add_v(v1); na++; }
                if (block_cnt[v2] == 0) { add_v(v2); na++; }
                int fill_tgt = fixed_sz ? tgt_sz : max_sz;
                while ((int)sel.size() < fill_tgt) {
                    int bw = -1;
                    double bd = ((int)sel.size() < min_sz) ? -1e300 : 0.0;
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
                    for (int i = 0; i < nc; ++i) add_v(drop[i]);
                }
            } else if (sel.size() >= 5) {
                // Ruin-and-recreate 3..6 vertices
                int k = min((int)sel.size(), 3 + (int)(rng() % 4));
                int drop[8];
                for (int t = 0; t < k; ++t) {
                    int idx = (int)(rng() % sel.size());
                    drop[t] = sel[idx]; rem_idx(idx);
                }
                int na = 0;
                int fill_tgt = fixed_sz ? tgt_sz : max_sz;
                bool rnd_fill = (rng() % 3 == 0);
                if (rnd_fill) {
                    int ord[N], nc = 0;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) ord[nc++] = w;
                    shuffle(ord, ord + nc, rng);
                    for (int i = 0; i < nc && (int)sel.size() < fill_tgt; ++i)
                        if (block_cnt[ord[i]] == 0) { add_v(ord[i]); na++; }
                } else {
                    while ((int)sel.size() < fill_tgt) {
                        int bw = -1;
                        double bd = ((int)sel.size() < min_sz) ? -1e300 : 0.0;
                        for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                            double sc = 2.0 * phi[w] + a[0];
                            if (sc > bd) { bd = sc; bw = w; }
                        }
                        if (bw < 0) break;
                        add_v(bw); na++;
                    }
                }
                double nw = score_fn(raw, (int)sel.size());
                if (nw < old_sc && u01(rng) >= exp((nw - old_sc) / T)) {
                    for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                    for (int t = 0; t < k; ++t) add_v(drop[t]);
                }
            }

            if ((int)sel.size() >= min_sz && (int)sel.size() <= max_sz && raw > lbest + 1e-12) {
                lbest = raw; lbest_sel = sel;
            }
        }

        if (lbest_sel.empty()) continue;

        // Exhaustive local polish: add, remove, exact 1-1, exact 1-for-k (k<=3)
        while (!sel.empty()) rem_idx((int)sel.size() - 1);
        for (int u : lbest_sel) add_v(u);
        bool imp = true;
        int piter = 0;
        while (imp && piter++ < 200) {
            imp = false;
            if (!fixed_sz) {
                for (int u = 0; u < N && (int)sel.size() < max_sz; ++u)
                    if (block_cnt[u] == 0 && 2.0 * phi[u] + a[0] > 1e-11) { add_v(u); imp = true; }
                for (int i = (int)sel.size() - 1; i >= 0 && (int)sel.size() > min_sz; --i) {
                    int u = sel[i];
                    if (-2.0 * (phi[u] - a[0]) - a[0] > 1e-11) { rem_idx(i); imp = true; }
                }
                if (imp) continue;
            }
            for (int i = 0; i < (int)sel.size(); ++i) {
                int u = sel[i]; double old = raw; rem_idx(i);
                int bw = -1; double bd = 1e-11;
                for (int w = 0; w < N; ++w) if (block_cnt[w] == 0 && w != u) {
                    double d = raw + 2.0 * phi[w] + a[0] - old;
                    if (d > bd) { bd = d; bw = w; }
                }
                if (bw >= 0) { add_v(bw); imp = true; break; }
                add_v(u);
            }
            if (imp) continue;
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
                for (int i = 0; i < nc; ++i) { drop[i] = sel[conf[i]]; rem_idx(conf[i]); }
                add_v(v);
                int na = 1;
                int fill_tgt = fixed_sz ? tgt_sz : max_sz;
                while ((int)sel.size() < fill_tgt) {
                    int bw = -1;
                    double bd = ((int)sel.size() < min_sz) ? -1e300 : 1e-12;
                    for (int w = 0; w < N; ++w) if (block_cnt[w] == 0) {
                        double sc = 2.0 * phi[w] + a[0];
                        if (sc > bd) { bd = sc; bw = w; }
                    }
                    if (bw < 0) break;
                    add_v(bw); na++;
                }
                if ((int)sel.size() >= min_sz && (int)sel.size() <= max_sz && raw > old + 1e-11) {
                    imp = true; break;
                }
                for (int t = 0; t < na; ++t) rem_idx((int)sel.size() - 1);
                for (int i = 0; i < nc; ++i) add_v(drop[i]);
            }
        }

        array<int, NO> cnt;
        double ex = eval_exact(sel, cnt);
        if (ex < -1e299) { cerr << "CONFLICT!\n"; return 2; }

        if (seen_vecs.insert(cnt).second) {
            saved.push_back({ex, (int)sel.size(), cnt, sel});
            if (elites.size() < 16 || ex > saved.front().val - 0.15 * scale) {
                elites.push_back(sel);
                if (elites.size() > 24) {
                    sort(saved.begin(), saved.end(), [](const Sol& x, const Sol& y){ return x.val > y.val; });
                    elites.clear();
                    for (int i = 0; i < min((int)saved.size(), 16); ++i) elites.push_back(saved[i].verts);
                }
            }
        }
        if (ex > gbest + 1e-12) {
            gbest = ex; gbest_sz = (int)sel.size(); gbest_sel = sel;
        }
    }

    sort(saved.begin(), saved.end(), [](const Sol& x, const Sol& y){ return x.val > y.val; });
    cout.precision(15);
    cout << "RANGE " << min_sz << " " << max_sz << " GBEST " << gbest << " SIZE " << gbest_sz << " N_UNIQUE " << saved.size();
    if (!gbest_sel.empty()) {
        array<int, NO> cnt; eval_exact(gbest_sel, cnt);
        cout << " CNT";
        for (int i = 0; i < NO; ++i) cout << " " << cnt[i];
    }
    cout << "\n";
    if (!gbest_sel.empty()) {
        cout << "VERTS";
        for (int u : gbest_sel) cout << " " << u;
        cout << "\n";
    }
    int n_out = min((int)saved.size(), out_limit);
    for (int i = 0; i < n_out; ++i) {
        cout << "TOP " << saved[i].val << " " << saved[i].sz;
        for (int j = 0; j < NO; ++j) cout << " " << saved[i].cnt[j];
        cout << "\n";
    }
    return 0;
}
