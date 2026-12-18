// Stage 5 Track 1B — 32-Core C++ Collective Cavity & Kempe-Ribbon Engine
// Targets:
//   1. q=3 LB-AC4 1-step 15D world record: >= 49,652,960 (> 3.2588391806^15)
//   2. q=2 LB-S3-1 asym 1-step 10D world record: >= 135,092 (> 3.2588391806^10)
//   3. q=2 Realisation drop-in for S3b/HetGao: b >= 12 at c = 367 (or asymmetric equivalent)
//
// Compile: g++ -O3 -march=native -fopenmp engine_q3.cpp -o engine_q3

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace std;

static constexpr int N5 = 16807;
static constexpr int DEG5 = 243;
static constexpr uint64_t TARGET_D10 = 135092ULL;
static constexpr uint64_t TARGET_D15 = 49652960ULL;
static constexpr double WAVE25_RATE = 3.258839180620259;

static const string OUT_DIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3";
static const string LOG_PATH = OUT_DIR + "/track1b.log";

static uint16_t NBR[N5][DEG5];
static uint8_t COORD[N5][5];
static int SUB7[7][7];
static int ADD7[7][7];
static uint16_t POW7[5] = {2401, 343, 49, 7, 1};

void log_msg(const string &s) {
    auto now = chrono::system_clock::now();
    time_t tt = chrono::system_clock::to_time_t(now);
    char buf[32];
    strftime(buf, sizeof(buf), "%H:%M:%S", localtime(&tt));
    string line = string("[") + buf + "] " + s;
    printf("%s\n", line.c_str());
    fflush(stdout);
    FILE *fp = fopen(LOG_PATH.c_str(), "a");
    if (fp) {
        fprintf(fp, "%s\n", line.c_str());
        fclose(fp);
    }
}

inline int pack5(int c0, int c1, int c2, int c3, int c4) {
    return (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
}

inline int sub_vec(int u, int v) {
    const uint8_t *cu = COORD[u];
    const uint8_t *cv = COORD[v];
    return SUB7[cu[0]][cv[0]] * 2401 + SUB7[cu[1]][cv[1]] * 343 +
           SUB7[cu[2]][cv[2]] * 49 + SUB7[cu[3]][cv[3]] * 7 + SUB7[cu[4]][cv[4]];
}

inline int add_vec(int u, int v) {
    const uint8_t *cu = COORD[u];
    const uint8_t *cv = COORD[v];
    return ADD7[cu[0]][cv[0]] * 2401 + ADD7[cu[1]][cv[1]] * 343 +
           ADD7[cu[2]][cv[2]] * 49 + ADD7[cu[3]][cv[3]] * 7 + ADD7[cu[4]][cv[4]];
}

inline bool is_close5(int u, int v) {
    const uint8_t *cu = COORD[u];
    const uint8_t *cv = COORD[v];
    for (int i = 0; i < 5; i++) {
        int d = SUB7[cu[i]][cv[i]];
        if (d > 1 && d < 6) return false;
    }
    return true;
}

inline int hamming5(int u, int v) {
    const uint8_t *cu = COORD[u];
    const uint8_t *cv = COORD[v];
    int h = 0;
    for (int i = 0; i < 5; i++) h += (cu[i] != cv[i]);
    return h;
}

void init_tables() {
    for (int a = 0; a < 7; a++)
        for (int b = 0; b < 7; b++) {
            SUB7[a][b] = (a - b + 7) % 7;
            ADD7[a][b] = (a + b) % 7;
        }
    for (int idx = 0; idx < N5; idx++) {
        int x = idx;
        for (int i = 4; i >= 0; i--) {
            COORD[idx][i] = x % 7;
            x /= 7;
        }
    }
    for (int idx = 0; idx < N5; idx++) {
        const uint8_t *c = COORD[idx];
        int p = 0;
        for (int d0 = -1; d0 <= 1; d0++) {
            int c0 = (c[0] + d0 + 7) % 7;
            for (int d1 = -1; d1 <= 1; d1++) {
                int c1 = (c[1] + d1 + 7) % 7;
                for (int d2 = -1; d2 <= 1; d2++) {
                    int c2 = (c[2] + d2 + 7) % 7;
                    for (int d3 = -1; d3 <= 1; d3++) {
                        int c3 = (c[3] + d3 + 7) % 7;
                        for (int d4 = -1; d4 <= 1; d4++) {
                            int c4 = (c[4] + d4 + 7) % 7;
                            NBR[idx][p++] = (uint16_t)pack5(c0, c1, c2, c3, c4);
                        }
                    }
                }
            }
        }
    }
}

vector<int> load_int_array_json(const string &path, const string &key) {
    ifstream f(path);
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    string pat = "\"" + key + "\"";
    size_t pos = s.find(pat);
    if (pos == string::npos) {
        fprintf(stderr, "Key %s not found in %s\n", key.c_str(), path.c_str());
        exit(1);
    }
    pos = s.find('[', pos);
    size_t end = s.find(']', pos);
    vector<int> res;
    int val = 0;
    bool in_num = false;
    for (size_t i = pos + 1; i < end; i++) {
        if (s[i] >= '0' && s[i] <= '9') {
            val = val * 10 + (s[i] - '0');
            in_num = true;
        } else if (in_num) {
            res.push_back(val);
            val = 0;
            in_num = false;
        }
    }
    if (in_num) res.push_back(val);
    return res;
}

bool verify_indep(const vector<int> &S) {
    for (size_t i = 0; i < S.size(); i++)
        for (size_t j = i + 1; j < S.size(); j++)
            if (is_close5(S[i], S[j])) return false;
    return true;
}

// Unique oriented copies of ref367 under ({+-1}^5 x| S_5) mod translations
struct OrientedRef {
    vector<uint16_t> pts; // 367 pts shifted so pts[0] == 0 (or canonical min)
    int perm_idx;
    int sign_mask;
};

vector<OrientedRef> UNIQUE_REFS;

void build_unique_oriented_refs(const vector<int> &ref367) {
    array<int, 5> perm = {0, 1, 2, 3, 4};
    set<vector<uint16_t>> seen;
    int p_idx = 0;
    do {
        for (int sm = 0; sm < 32; sm++) {
            vector<uint16_t> q(ref367.size());
            for (size_t i = 0; i < ref367.size(); i++) {
                const uint8_t *c = COORD[ref367[i]];
                int nc[5];
                for (int d = 0; d < 5; d++) {
                    int val = c[perm[d]];
                    if ((sm >> d) & 1) val = (7 - val) % 7;
                    nc[d] = val;
                }
                q[i] = (uint16_t)pack5(nc[0], nc[1], nc[2], nc[3], nc[4]);
            }
            // Canonicalize translation: shift by -min_pt? Wait: different shifts can give same set!
            // Actually just check if q is a translate of any seen? Better: test against ref367 orbit!
            // Even simpler: normalize by subtracting centroid mod 7? Centroid sum of 367 pts mod 7:
            // gcd(367, 7) = 1 (367 = 52*7 + 3)! So sum(x) mod 7 determines unique canonical translate!
            int s[5] = {0, 0, 0, 0, 0};
            for (uint16_t v : q)
                for (int d = 0; d < 5; d++) s[d] = (s[d] + COORD[v][d]) % 7;
            // 367 mod 7 = 3, inverse of 3 mod 7 is 5 (3*5 = 15 = 1 mod 7)
            int sh[5];
            for (int d = 0; d < 5; d++) sh[d] = (s[d] * 5) % 7;
            int sh_id = pack5(sh[0], sh[1], sh[2], sh[3], sh[4]);
            for (size_t i = 0; i < q.size(); i++) q[i] = (uint16_t)sub_vec(q[i], sh_id);
            sort(q.begin(), q.end());
            if (seen.insert(q).second) {
                UNIQUE_REFS.push_back({move(q), p_idx, sm});
            }
        }
        p_idx++;
    } while (next_permutation(perm.begin(), perm.end()));
}

// Exact q=2 asymmetric score (given nbr masks m0, m1)
struct Q2Score {
    uint64_t card10 = 0;
    int B = 0, b0 = 0, b1 = 0, N = 0, X0 = 0, X1 = 0, dropped = 0;
    int ref_idx = -1, shift = 0;
};

inline Q2Score eval_q2_exact(int nB, int b0, int b1, const uint8_t *m0, const uint8_t *m1,
                             const vector<uint16_t> &Q, int shift) {
    int nN = 0, nX0 = 0, nX1 = 0, nBoth = 0;
    for (uint16_t q : Q) {
        int x = add_vec(q, shift);
        uint8_t h0 = m0[x], h1 = m1[x];
        if (h0 & h1) nBoth++;
        else if (h0) nX0++;
        else if (h1) nX1++;
        else nN++;
    }
    int bb0 = b0, bb1 = b1, xx0 = nX0, xx1 = nX1;
    if (bb1 > bb0) { swap(bb0, bb1); swap(xx0, xx1); }
    uint64_t card10 = (uint64_t)nB * nB + (uint64_t)bb0 * (2 * nN + xx0 + xx1) + (uint64_t)bb1 * (xx0 + xx1);
    return {card10, nB, bb0, bb1, nN, xx0, xx1, nBoth, -1, shift};
}

// Exact q=3 LB-AC4 3-regime decoupled score over all 6 permutations of (P0, P1, P2)
struct Q3Score {
    uint64_t card15 = 0;
    int B = 0, b[3] = {0, 0, 0};
    int N = 0, D1 = 0, D2 = 0, dropped3 = 0;
    int ref_idx = -1, shift = 0;
};

static const int PERMS6[6][3] = {
    {0,1,2}, {0,2,1}, {1,0,2}, {1,2,0}, {2,0,1}, {2,1,0}
};

inline Q3Score eval_q3_exact(int nB, const int bs[3], const uint8_t *m0, const uint8_t *m1, const uint8_t *m2,
                             const vector<uint16_t> &Q, int shift) {
    int cnt[8] = {0,0,0,0,0,0,0,0};
    for (uint16_t q : Q) {
        int x = add_vec(q, shift);
        int code = m0[x] | (m1[x] << 1) | (m2[x] << 2);
        cnt[code]++;
    }
    uint64_t best = 0;
    int best_p = 0;
    uint64_t B3 = (uint64_t)nB * nB * nB;
    uint64_t nN = (uint64_t)cnt[0];
    for (int p = 0; p < 6; p++) {
        int i0 = PERMS6[p][0], i1 = PERMS6[p][1], i2 = PERMS6[p][2];
        uint64_t b0 = bs[i0], b1 = bs[i1], b2 = bs[i2];
        uint64_t cX0 = cnt[1 << i0];
        uint64_t cX1 = cnt[1 << i1];
        uint64_t cX2 = cnt[1 << i2];
        uint64_t cX01 = cnt[(1 << i0) | (1 << i1)];
        uint64_t cX02 = cnt[(1 << i0) | (1 << i2)];
        uint64_t cX12 = cnt[(1 << i1) | (1 << i2)];
        uint64_t nD1 = cX0 + cX1 + cX2;
        uint64_t nD2 = cX01 + cX02 + cX12;
        uint64_t reg0 = 3ULL * b0 * nN * nN;
        uint64_t reg1 = 3ULL * nN * (b0 * (nD1 + cX12) + b1 * (cX0 + cX1 + cX02) + b2 * (cX2 + cX01));
        uint64_t reg2 = (b0 + b1 + b2) * nD1 * (nD1 + nD2);
        uint64_t card = B3 + reg0 + reg1 + reg2;
        if (card > best) {
            best = card;
            best_p = p;
        }
    }
    Q3Score res;
    res.card15 = best;
    res.B = nB;
    for (int k = 0; k < 3; k++) res.b[k] = bs[PERMS6[best_p][k]];
    res.N = cnt[0];
    res.D1 = cnt[1] + cnt[2] + cnt[4];
    res.D2 = cnt[3] + cnt[5] + cnt[6];
    res.dropped3 = cnt[7];
    res.shift = shift;
    return res;
}

// Fast global optimizer over ALL 64.5M symmetries of ref367 for q=2!
Q2Score best_X_q2_global(int nB, const vector<int> &P0, const vector<int> &P1) {
    uint8_t m0[N5], m1[N5];
    memset(m0, 0, sizeof(m0));
    memset(m1, 0, sizeof(m1));
    for (int v : P0) for (int k = 0; k < DEG5; k++) m0[NBR[v][k]] = 1;
    for (int v : P1) for (int k = 0; k < DEG5; k++) m1[NBR[v][k]] = 1;

    vector<uint16_t> bad2;
    bad2.reserve(2048);
    for (int v = 0; v < N5; v++) if (m0[v] & m1[v]) bad2.push_back((uint16_t)v);

    int b0 = (int)P0.size(), b1 = (int)P1.size();
    Q2Score global_best;
    int n_refs = (int)UNIQUE_REFS.size();

    #pragma omp parallel
    {
        vector<uint16_t> hit(N5, 0);
        Q2Score local_best;
        #pragma omp for schedule(static)
        for (int ri = 0; ri < n_refs; ri++) {
            const auto &Q = UNIQUE_REFS[ri].pts;
            fill(hit.begin(), hit.end(), 0);
            for (uint16_t u : bad2) {
                for (uint16_t q : Q) {
                    hit[sub_vec(u, q)]++;
                }
            }
            // Find min hits
            uint16_t mn = 1000;
            for (int t = 0; t < N5; t++) if (hit[t] < mn) mn = hit[t];
            uint16_t thresh = mn + 1;
            for (int t = 0; t < N5; t++) {
                if (hit[t] <= thresh) {
                    Q2Score sc = eval_q2_exact(nB, b0, b1, m0, m1, Q, t);
                    sc.ref_idx = ri;
                    if (sc.card10 > local_best.card10) local_best = sc;
                }
            }
        }
        #pragma omp critical
        {
            if (local_best.card10 > global_best.card10) global_best = local_best;
        }
    }
    return global_best;
}

// Fast global optimizer over ALL 64.5M symmetries of ref367 for q=3 LB-AC4!
Q3Score best_X_q3_global(int nB, const vector<int> &P0, const vector<int> &P1, const vector<int> &P2) {
    uint8_t m0[N5], m1[N5], m2[N5];
    memset(m0, 0, sizeof(m0));
    memset(m1, 0, sizeof(m1));
    memset(m2, 0, sizeof(m2));
    for (int v : P0) for (int k = 0; k < DEG5; k++) m0[NBR[v][k]] = 1;
    for (int v : P1) for (int k = 0; k < DEG5; k++) m1[NBR[v][k]] = 1;
    for (int v : P2) for (int k = 0; k < DEG5; k++) m2[NBR[v][k]] = 1;

    vector<uint16_t> bad3, bad2;
    bad3.reserve(1024);
    bad2.reserve(4096);
    for (int v = 0; v < N5; v++) {
        int c = m0[v] + m1[v] + m2[v];
        if (c == 3) bad3.push_back((uint16_t)v);
        else if (c == 2) bad2.push_back((uint16_t)v);
    }

    int bs[3] = {(int)P0.size(), (int)P1.size(), (int)P2.size()};
    Q3Score global_best;
    int n_refs = (int)UNIQUE_REFS.size();

    #pragma omp parallel
    {
        vector<uint32_t> pen(N5, 0);
        Q3Score local_best;
        #pragma omp for schedule(static)
        for (int ri = 0; ri < n_refs; ri++) {
            const auto &Q = UNIQUE_REFS[ri].pts;
            fill(pen.begin(), pen.end(), 0);
            // Weight triple shadow by 8, pairwise shadow by 1 (in LB-AC4 dropping 1 triple costs ~3*b*c ~ 27,000,
            // moving 1 vertex from D1 to D2 costs ~b*c/3 ~ 3,000, ratio ~9!)
            for (uint16_t u : bad3) {
                for (uint16_t q : Q) pen[sub_vec(u, q)] += 8;
            }
            for (uint16_t u : bad2) {
                for (uint16_t q : Q) pen[sub_vec(u, q)] += 1;
            }
            uint32_t mn = 1000000000U;
            for (int t = 0; t < N5; t++) if (pen[t] < mn) mn = pen[t];
            uint32_t thresh = mn + 3;
            for (int t = 0; t < N5; t++) {
                if (pen[t] <= thresh) {
                    Q3Score sc = eval_q3_exact(nB, bs, m0, m1, m2, Q, t);
                    sc.ref_idx = ri;
                    if (sc.card15 > local_best.card15) local_best = sc;
                }
            }
        }
        #pragma omp critical
        {
            if (local_best.card15 > global_best.card15) global_best = local_best;
        }
    }
    return global_best;
}

// Fast local repair / MaxIS on a cavity graph H_cav(B) with optional repulsion penalty!
// Repulsion weight rep[v] >= 0 penalizes vertices that overlap heavily with prior ports.
vector<int> solve_cavity_fast(const vector<int> &cav_verts,
                              const vector<double> &rep_penalty,
                              int target_min_size,
                              mt19937_64 &rng,
                              int n_restarts = 200,
                              int iter_per_restart = 4000) {
    int m = (int)cav_verts.size();
    if (m == 0) return {};
    // Build adjacency list inside cav_verts
    vector<vector<int>> adj(m);
    for (int i = 0; i < m; i++) {
        for (int j = i + 1; j < m; j++) {
            if (is_close5(cav_verts[i], cav_verts[j])) {
                adj[i].push_back(j);
                adj[j].push_back(i);
            }
        }
    }

    vector<int> best_sol;
    double best_score = -1e18;
    vector<int> order(m);
    iota(order.begin(), order.end(), 0);
    vector<uint8_t> in_s(m);
    vector<int> blk(m);
    vector<int> cur;
    cur.reserve(64);

    for (int r = 0; r < n_restarts; r++) {
        fill(in_s.begin(), in_s.end(), 0);
        fill(blk.begin(), blk.end(), 0);
        cur.clear();

        // Randomized greedy biased toward low degree & low rep_penalty
        shuffle(order.begin(), order.end(), rng);
        if (r % 3 != 0) {
            vector<double> key(m);
            double mult = 0.5 + (r % 5) * 0.5;
            for (int i = 0; i < m; i++)
                key[i] = (double)adj[i].size() + rep_penalty[i] * mult + (double)(rng() & 255) * 0.02;
            sort(order.begin(), order.end(), [&](int a, int b) {
                return key[a] < key[b];
            });
        }
        for (int u : order) {
            if (blk[u] == 0) {
                in_s[u] = 1;
                cur.push_back(u);
                for (int w : adj[u]) blk[w]++;
            }
        }

        // Fast (1,1) / (1,2) / plateau swap + simulated annealing inside cavity
        auto add_v = [&](int u) {
            in_s[u] = 1;
            cur.push_back(u);
            for (int w : adj[u]) blk[w]++;
        };
        auto rem_v = [&](int u) {
            in_s[u] = 0;
            for (int w : adj[u]) blk[w]--;
            for (size_t i = 0; i < cur.size(); i++) {
                if (cur[i] == u) {
                    cur[i] = cur.back();
                    cur.pop_back();
                    break;
                }
            }
        };

        for (int it = 0; it < iter_per_restart; it++) {
            // Try adding any free vertex
            bool added = false;
            for (int u = 0; u < m; u++) {
                if (!in_s[u] && blk[u] == 0) {
                    add_v(u);
                    added = true;
                }
            }
            if (added) continue;

            // Pick a candidate u with blk[u] == 1 (1-swap) or random kick
            int picked = -1;
            int tries = 8;
            while (tries--) {
                int u = rng() % m;
                if (!in_s[u] && blk[u] == 1) {
                    picked = u;
                    break;
                }
            }
            if (picked >= 0) {
                // Find unique blocker
                int blocker = -1;
                for (int w : adj[picked]) {
                    if (in_s[w]) { blocker = w; break; }
                }
                if (blocker >= 0) {
                    // Check how many vertices become free if we swap blocker -> picked
                    rem_v(blocker);
                    add_v(picked);
                    // Greedily fill any newly freed vertices!
                    int newly_added = 0;
                    for (int w : adj[blocker]) {
                        if (!in_s[w] && blk[w] == 0) {
                            add_v(w);
                            newly_added++;
                        }
                    }
                    if (newly_added == 0) {
                        // Accept (1,1) plateau move if better rep_penalty or with prob
                        double dpen = rep_penalty[picked] - rep_penalty[blocker];
                        if (dpen > 0 && (rng() % 100) < 70) {
                            rem_v(picked);
                            add_v(blocker);
                        }
                    }
                }
            } else if (!cur.empty() && (rng() % 10) == 0) {
                // Random (2 -> ?) kick: remove 2 vertices and greedily refill
                int k = min((int)cur.size(), 2);
                vector<int> removed;
                for (int j = 0; j < k; j++) {
                    int u = cur[rng() % cur.size()];
                    rem_v(u);
                    removed.push_back(u);
                }
                // Refill randomly
                for (int j = 0; j < m; j++) {
                    int u = (j + (int)(rng() % m)) % m;
                    if (!in_s[u] && blk[u] == 0) add_v(u);
                }
            }

            if ((int)cur.size() >= target_min_size) {
                double pen_sum = 0.0;
                for (int u : cur) pen_sum += rep_penalty[u];
                double sc = (double)cur.size() * 1000.0 - pen_sum;
                if (sc > best_score) {
                    best_score = sc;
                    best_sol.clear();
                    for (int u : cur) best_sol.push_back(cav_verts[u]);
                }
            }
        }
    }
    sort(best_sol.begin(), best_sol.end());
    return best_sol;
}

void save_witness(const string &fname, const vector<int> &B,
                  const vector<vector<int>> &Ps, const vector<int> &X,
                  const string &meta) {
    string path = OUT_DIR + "/" + fname;
    ofstream f(path);
    f << "{\n  \"meta\": \"" << meta << "\",\n";
    auto dump_vec = [&](const string &k, const vector<int> &v, bool comma) {
        f << "  \"" << k << "\": [";
        for (size_t i = 0; i < v.size(); i++) {
            if (i) f << ",";
            f << v[i];
        }
        f << "]" << (comma ? "," : "") << "\n";
    };
    dump_vec("B", B, true);
    for (size_t i = 0; i < Ps.size(); i++) dump_vec("P" + to_string(i), Ps[i], true);
    dump_vec("X", X, false);
    f << "}\n";
    f.close();
}

int main() {
    auto t_start = chrono::steady_clock::now();
    init_tables();
    string data_path = OUT_DIR + "/baseR5_data.json";
    vector<int> ref367 = load_int_array_json(data_path, "I_tandon");
    vector<int> tB5 = load_int_array_json(data_path, "tB5");
    vector<int> tPH5 = load_int_array_json(data_path, "tPH5");
    vector<int> tPV5 = load_int_array_json(data_path, "tPV5");

    build_unique_oriented_refs(ref367);
    log_msg("C++ Engine initialized: 32 cores ready (" + to_string(omp_get_max_threads()) +
            " threads), UNIQUE_REFS = " + to_string(UNIQUE_REFS.size()) +
            " (from 3,840 signed perms => |Aut(ref367)| = " + to_string(3840 / (int)UNIQUE_REFS.size()) + ")");

    // Sanity check our fast global 64.5M X-optimizer on baseR5!
    auto t0 = chrono::steady_clock::now();
    Q2Score cal2 = best_X_q2_global((int)tB5.size(), tPH5, tPV5);
    double dt_cal = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    {
        char buf[256];
        snprintf(buf, sizeof(buf),
                 "CALIB 64.5M-sym X-opt on baseR5 in %.3fs: card10=%llu (rate=%.8f), c_clean=%d (dropped=%d), N=%d, X0=%d, X1=%d",
                 dt_cal, (unsigned long long)cal2.card10, pow((double)cal2.card10, 0.1),
                 cal2.N + cal2.X0 + cal2.X1, cal2.dropped, cal2.N, cal2.X0, cal2.X1);
        log_msg(buf);
    }

    // =========================================================================
    // STRIKE 1: Exact 64.5M-Symmetry Self-Overlap Scan of ref367!
    // =========================================================================
    log_msg("=== STRIKE 1: Exact 64.5M-Symmetry Self-Overlap Scan of ref367 ===");
    uint8_t in_ref[N5];
    memset(in_ref, 0, sizeof(in_ref));
    for (int v : ref367) in_ref[v] = 1;

    struct OverlapHit {
        int overlap;
        int ri;
        int shift;
    };
    vector<OverlapHit> top_overlaps;
    int max_ov = 0;

    #pragma omp parallel
    {
        vector<uint16_t> ov(N5, 0);
        vector<OverlapHit> loc;
        #pragma omp for schedule(static)
        for (int ri = 0; ri < (int)UNIQUE_REFS.size(); ri++) {
            const auto &Q = UNIQUE_REFS[ri].pts;
            fill(ov.begin(), ov.end(), 0);
            for (int u : ref367) {
                for (uint16_t q : Q) ov[sub_vec(u, q)]++;
            }
            for (int t = 0; t < N5; t++) {
                if (ov[t] >= 200 && ov[t] < 367) {
                    loc.push_back({ov[t], ri, t});
                }
            }
        }
        #pragma omp critical
        {
            for (auto &h : loc) {
                top_overlaps.push_back(h);
                if (h.overlap > max_ov) max_ov = h.overlap;
            }
        }
    }
    sort(top_overlaps.begin(), top_overlaps.end(),
         [](const OverlapHit &a, const OverlapHit &b) { return a.overlap > b.overlap; });
    log_msg("Strike 1 complete: found " + to_string(top_overlaps.size()) +
            " nontrivial symmetries with overlap >= 200 (max nontrivial overlap = " + to_string(max_ov) + ")");
    for (int i = 0; i < min((int)top_overlaps.size(), 15); i++) {
        auto &h = top_overlaps[i];
        vector<int> I1;
        for (uint16_t q : UNIQUE_REFS[h.ri].pts) I1.push_back(add_vec(q, h.shift));
        vector<int> B, P0, P1;
        uint8_t in1[N5] = {0};
        for (int v : I1) in1[v] = 1;
        for (int v : ref367) { if (in1[v]) B.push_back(v); else P0.push_back(v); }
        for (int v : I1) { if (!in_ref[v]) P1.push_back(v); }
        // Decompose bipartite graph G[P0 U P1] into Kempe components!
        int np = (int)P0.size();
        vector<int> vis(2 * np, 0);
        vector<pair<int, int>> comps;
        for (int s = 0; s < 2 * np; s++) {
            if (vis[s]) continue;
            vector<int> st = {s};
            vis[s] = 1;
            int c0 = 0, c1 = 0;
            while (!st.empty()) {
                int x = st.back(); st.pop_back();
                if (x < np) {
                    c0++;
                    for (int y = 0; y < np; y++)
                        if (!vis[np + y] && is_close5(P0[x], P1[y])) { vis[np + y] = 1; st.push_back(np + y); }
                } else {
                    c1++;
                    for (int y = 0; y < np; y++)
                        if (!vis[y] && is_close5(P1[x - np], P0[y])) { vis[y] = 1; st.push_back(y); }
                }
            }
            comps.push_back({c0, c1});
        }
        Q2Score q2 = best_X_q2_global((int)B.size(), P0, P1);
        char buf[300];
        snprintf(buf, sizeof(buf),
                 "  Sym#%d: overlap=%d (b=%d), Kempe_comps=%zu, best q2 card10=%llu (rate=%.7f, c=%d, drop=%d)",
                 i, h.overlap, np, comps.size(), (unsigned long long)q2.card10,
                 pow((double)q2.card10, 0.1), q2.N + q2.X0 + q2.X1, q2.dropped);
        log_msg(buf);
    }

    // =========================================================================
    // STRIKE 2: Analyze G_{cnt=2} Soft Network on ref367 + Multi-Pocket &
    //           Direct Kempe-LNS / Below-Jamming 365/366 Cavity Exploration!
    // =========================================================================
    log_msg("=== STRIKE 2: G_{cnt=2} Soft Network & Collective Cavity Discovery ===");
    int cov[N5] = {0};
    int blk1[N5], blk2[N5];
    for (int i = 0; i < N5; i++) blk1[i] = blk2[i] = -1;
    int ref_idx_of[N5];
    fill(ref_idx_of, ref_idx_of + N5, -1);
    for (int i = 0; i < (int)ref367.size(); i++) ref_idx_of[ref367[i]] = i;

    for (int i = 0; i < (int)ref367.size(); i++) {
        int u = ref367[i];
        for (int k = 0; k < DEG5; k++) {
            int w = NBR[u][k];
            if (cov[w] == 0) blk1[w] = i;
            else if (cov[w] == 1) blk2[w] = i;
            cov[w]++;
        }
    }

    // Build soft-pair graph G_{cnt=2} on the 367 vertices of ref367
    vector<vector<pair<int, int>>> soft_adj(367);
    vector<int> soft_deg(367, 0);
    map<pair<int, int>, vector<int>> pair_freed;
    for (int w = 0; w < N5; w++) {
        if (cov[w] == 2) {
            int a = blk1[w], b = blk2[w];
            if (a > b) swap(a, b);
            pair_freed[{a, b}].push_back(w);
        }
    }
    int n_swap22 = 0;
    for (auto &kv : pair_freed) {
        int a = kv.first.first, b = kv.first.second;
        int cnt = (int)kv.second.size();
        soft_adj[a].push_back({b, cnt});
        soft_adj[b].push_back({a, cnt});
        soft_deg[a] += cnt;
        soft_deg[b] += cnt;
        // Check if freed vertices contain an independent pair (exact 2->2 swap!)
        bool has_indep2 = false;
        const auto &fv = kv.second;
        for (size_t i = 0; i < fv.size() && !has_indep2; i++)
            for (size_t j = i + 1; j < fv.size(); j++)
                if (!is_close5(fv[i], fv[j])) { has_indep2 = true; break; }
        if (has_indep2) n_swap22++;
    }
    log_msg("  G_{cnt=2}: " + to_string(pair_freed.size()) + " soft pairs across 367 verts; exact (2->2) swap pairs = " +
            to_string(n_swap22));

    // Also identify the 8 single-site mobile ports
    vector<int> mobile8;
    for (int w = 0; w < N5; w++) {
        if (cov[w] == 1 && ref_idx_of[w] == -1) mobile8.push_back(blk1[w]);
    }
    sort(mobile8.begin(), mobile8.end());
    mobile8.erase(unique(mobile8.begin(), mobile8.end()), mobile8.end());
    log_msg("  Mobile single-site indices in ref367: " + to_string(mobile8.size()));

    // Build close-proximity adjacency on ref367 (two ref367 verts share at least one common neighbor in C_7^5!)
    vector<vector<pair<int, int>>> ref_near(367);
    {
        vector<int> touch(367, 0);
        for (int i = 0; i < 367; i++) {
            // Find vertices within L_inf distance <= 2 in C_7^5 (i.e. N[u] ∩ N[v] != empty!)
            for (int j = i + 1; j < 367; j++) {
                const uint8_t *ca = COORD[ref367[i]];
                const uint8_t *cb = COORD[ref367[j]];
                int ov = 1;
                for (int d = 0; d < 5; d++) {
                    int diff = SUB7[ca[d]][cb[d]];
                    if (diff > 3) diff = 7 - diff;
                    if (diff == 0) ov *= 3;
                    else if (diff == 1) ov *= 2;
                    else if (diff == 2) ov *= 1;
                    else { ov = 0; break; }
                }
                if (ov > 0) {
                    ref_near[i].push_back({j, ov});
                    ref_near[j].push_back({i, ov});
                }
            }
        }
    }

    // Generate DIVERSE non-rigid cutouts P0 of ref367 (b0 in [10..42]):
    //   Type A: Soft-graph G_{cnt=2} greedy/BFS chains anchored at mobile8 & high-soft_deg verts
    //   Type B: 1D filament / directional crowdion strips (along B5 directions / coordinate strips)
    //   Type C: Multi-pocket unions around subsets of mobile8 + their cnt=2 neighbors
    //   Type D: Direct Kempe/LNS random-walk cutouts discovered by freeing random-walk neighborhoods
    vector<vector<int>> cutouts; // each is sorted indices in [0..366]
    set<vector<int>> seen_cutouts;
    mt19937_64 rng_main(20261205ULL);

    auto add_cutout = [&](vector<int> idxs) {
        sort(idxs.begin(), idxs.end());
        idxs.erase(unique(idxs.begin(), idxs.end()), idxs.end());
        if (idxs.size() >= 10 && idxs.size() <= 45 && seen_cutouts.insert(idxs).second) {
            cutouts.push_back(move(idxs));
        }
    };

    // Type A & C: Soft-network BFS & multi-pocket around mobile8
    for (int target_b : {12, 15, 18, 20, 22, 24, 26, 28, 30, 34, 38}) {
        // Multi-pocket expanding all 8 mobile ports simultaneously along soft_adj / ref_near
        {
            vector<int> cur = mobile8;
            vector<uint8_t> used(367, 0);
            for (int x : cur) used[x] = 1;
            while ((int)cur.size() < target_b) {
                int best_u = -1, best_sc = -1;
                for (int u = 0; u < 367; u++) {
                    if (used[u]) continue;
                    int sc = soft_deg[u] * 3;
                    for (auto &e : soft_adj[u]) if (used[e.first]) sc += e.second * 20;
                    for (auto &e : ref_near[u]) if (used[e.first]) sc += e.second;
                    if (sc > best_sc) { best_sc = sc; best_u = u; }
                }
                if (best_u < 0) break;
                used[best_u] = 1;
                cur.push_back(best_u);
            }
            add_cutout(cur);
        }
        // Soft-network walks from different seeds
        for (int trial = 0; trial < 12; trial++) {
            int seed = (trial < (int)mobile8.size()) ? mobile8[trial] : (int)(rng_main() % 367);
            vector<int> cur = {seed};
            vector<uint8_t> used(367, 0);
            used[seed] = 1;
            while ((int)cur.size() < target_b) {
                // Pick next vertex connected via soft_adj (or ref_near)
                vector<pair<int, int>> cands;
                for (int u : cur) {
                    for (auto &e : soft_adj[u])
                        if (!used[e.first]) cands.push_back({e.first, e.second * 10});
                }
                if (cands.empty()) {
                    for (int u : cur)
                        for (auto &e : ref_near[u])
                            if (!used[e.first]) cands.push_back({e.first, e.second});
                }
                if (cands.empty()) break;
                // Weighted pick biased to high connection or chain-like (low overlap with rest = 1D filament!)
                int pick = cands[rng_main() % cands.size()].first;
                if (trial % 2 == 0) {
                    // 1D chain: extend from the LAST added vertex!
                    int last = cur.back();
                    vector<int> lc;
                    for (auto &e : soft_adj[last]) if (!used[e.first]) lc.push_back(e.first);
                    if (lc.empty()) for (auto &e : ref_near[last]) if (!used[e.first]) lc.push_back(e.first);
                    if (!lc.empty()) pick = lc[rng_main() % lc.size()];
                }
                used[pick] = 1;
                cur.push_back(pick);
            }
            add_cutout(cur);
        }
    }

    // Type B: Hyperplane / 2D-slice / 1D-slab ribbons in Z_7^5 (e.g. fixing 2 coords or linear dot product)
    for (int c1 = 0; c1 < 5; c1++) {
        for (int c2 = c1 + 1; c2 < 5; c2++) {
            for (int v1 = 0; v1 < 7; v1++) {
                for (int v2 = 0; v2 < 7; v2++) {
                    // Strip where coord c1 in {v1, v1+1} and coord c2 in {v2, v2+1}
                    vector<int> strip;
                    for (int i = 0; i < 367; i++) {
                        int a = COORD[ref367[i]][c1], b = COORD[ref367[i]][c2];
                        if ((a == v1 || a == (v1 + 1) % 7) && (b == v2 || b == (v2 + 1) % 7))
                            strip.push_back(i);
                    }
                    add_cutout(strip);
                }
            }
        }
    }

    log_msg("Generated " + to_string(cutouts.size()) + " diverse non-rigid cutouts (soft-chains, mobile8-pockets, 2D ribbons). Evaluating cavity entropy & LB-AC4/LB-S3-1 across 32 cores...");

    atomic<uint64_t> best_q2_card(134753ULL);
    atomic<uint64_t> best_q3_card(49495055ULL);
    atomic<int> best_b_c367(8);
    atomic<int> done_cnt(0);

    // Parallel evaluation of cutouts!
    #pragma omp parallel
    {
        mt19937_64 rng(99991ULL + omp_get_thread_num() * 1337ULL);
        uint8_t bulk_nbr[N5];
        uint8_t p0_nbr[N5], p1_nbr[N5];

        #pragma omp for schedule(dynamic, 1)
        for (int ci = 0; ci < (int)cutouts.size(); ci++) {
            const auto &cut = cutouts[ci];
            int b0 = (int)cut.size();
            vector<uint8_t> in_cut(367, 0);
            for (int idx : cut) in_cut[idx] = 1;

            vector<int> B, P0;
            B.reserve(367 - b0);
            P0.reserve(b0);
            memset(bulk_nbr, 0, sizeof(bulk_nbr));
            memset(p0_nbr, 0, sizeof(p0_nbr));
            for (int i = 0; i < 367; i++) {
                if (in_cut[i]) {
                    P0.push_back(ref367[i]);
                    for (int k = 0; k < DEG5; k++) p0_nbr[NBR[ref367[i]][k]] = 1;
                } else {
                    B.push_back(ref367[i]);
                    for (int k = 0; k < DEG5; k++) bulk_nbr[NBR[ref367[i]][k]] = 1;
                }
            }

            // Build cavity H_cav(B) = V \ N[B]
            vector<int> cav;
            for (int v = 0; v < N5; v++) if (!bulk_nbr[v]) cav.push_back(v);

            // Compute exact shadow-overlap penalty of each cavity vertex v with N[P0]!
            // (Rewards Hamming-4/5 corner-diagonal moves with overlap 32-48 instead of 243!)
            vector<double> rep1(cav.size(), 0.0);
            for (size_t i = 0; i < cav.size(); i++) {
                int v = cav[i];
                int ov = 0;
                for (int k = 0; k < DEG5; k++) ov += p0_nbr[NBR[v][k]];
                rep1[i] = (double)ov / 243.0 * 10.0; // 0..10 scale
                // Extra penalty if v is literally in P0!
                if (find(P0.begin(), P0.end(), v) != P0.end()) rep1[i] += 15.0;
            }

            // Solve for collective P1 (allowing below-jamming b0 - 2!)
            vector<int> P1 = solve_cavity_fast(cav, rep1, max(1, b0 - 2), rng, 80, 1500);
            if ((int)P1.size() < b0 - 2 || P1 == P0) {
                int dc = ++done_cnt;
                if (dc % 100 == 0) {
                    log_msg("  [Strike 2 progress] " + to_string(dc) + "/" + to_string(cutouts.size()) +
                            " cutouts | best_q2=" + to_string(best_q2_card.load()) +
                            " | best_q3=" + to_string(best_q3_card.load()) +
                            " | best_b(c=367)=" + to_string(best_b_c367.load()));
                }
                continue;
            }

            // Build P1 neighborhood & repulsion for P2 (minimizing overlap with BOTH P0 and P1!)
            memset(p1_nbr, 0, sizeof(p1_nbr));
            for (int v : P1) for (int k = 0; k < DEG5; k++) p1_nbr[NBR[v][k]] = 1;

            vector<double> rep2(cav.size(), 0.0);
            for (size_t i = 0; i < cav.size(); i++) {
                int v = cav[i];
                int ov_both = 0, ov_any = 0;
                for (int k = 0; k < DEG5; k++) {
                    int w = NBR[v][k];
                    if (p0_nbr[w] & p1_nbr[w]) ov_both++;
                    else if (p0_nbr[w] | p1_nbr[w]) ov_any++;
                }
                // Triple shadow penalized 8x more than pairwise!
                rep2[i] = (ov_both * 8.0 + ov_any) / 243.0 * 6.0;
                if (find(P0.begin(), P0.end(), v) != P0.end()) rep2[i] += 12.0;
                if (find(P1.begin(), P1.end(), v) != P1.end()) rep2[i] += 12.0;
            }
            vector<int> P2 = solve_cavity_fast(cav, rep2, max(1, b0 - 2), rng, 80, 1500);

            // Count distinct vertices between P0, P1, P2
            // Compute actual reduced bulk if P0, P1 share vertices!
            // Note: for q=2, strip B_2 = B U (P0 ∩ P1) so P0', P1' are disjoint!
            vector<int> B2 = B, P0_2, P1_2;
            {
                unordered_set<int> s1(P1.begin(), P1.end());
                unordered_set<int> s0(P0.begin(), P0.end());
                for (int v : P0) { if (s1.count(v)) B2.push_back(v); else P0_2.push_back(v); }
                for (int v : P1) { if (!s0.count(v)) P1_2.push_back(v); }
            }

            // Evaluate best X over ALL 64.5M symmetries for q=2 (ONLY inside single-thread call, no nested omp!)
            // Actually run fast single-thread scan over UNIQUE_REFS (384 refs * ~800 bad2 * 367 ~ 100M ops = 0.1s/thread!)
            if (P0_2.size() >= 9 && P1_2.size() >= 9) {
                uint8_t m0[N5] = {0}, m1[N5] = {0};
                for (int v : P0_2) for (int k = 0; k < DEG5; k++) m0[NBR[v][k]] = 1;
                for (int v : P1_2) for (int k = 0; k < DEG5; k++) m1[NBR[v][k]] = 1;
                vector<uint16_t> bad2;
                for (int v = 0; v < N5; v++) if (m0[v] & m1[v]) bad2.push_back((uint16_t)v);

                Q2Score best2;
                vector<uint16_t> hit(N5);
                for (int ri = 0; ri < (int)UNIQUE_REFS.size(); ri++) {
                    const auto &Q = UNIQUE_REFS[ri].pts;
                    fill(hit.begin(), hit.end(), 0);
                    for (uint16_t u : bad2)
                        for (uint16_t q : Q) hit[sub_vec(u, q)]++;
                    uint16_t mn = 1000;
                    for (int t = 0; t < N5; t++) if (hit[t] < mn) mn = hit[t];
                    for (int t = 0; t < N5; t++) {
                        if (hit[t] <= mn) {
                            Q2Score sc = eval_q2_exact((int)B2.size(), (int)P0_2.size(), (int)P1_2.size(), m0, m1, Q, t);
                            sc.ref_idx = ri;
                            if (sc.card10 > best2.card10) best2 = sc;
                        }
                    }
                }
                if (best2.card10 > best_q2_card.load() ||
                    (best2.dropped == 0 && min(best2.b0, best2.b1) > best_b_c367.load() && best2.B + best2.b0 == 367)) {
                    #pragma omp critical
                    {
                        bool improved = false;
                        if (best2.card10 > best_q2_card.load()) {
                            best_q2_card.store(best2.card10);
                            improved = true;
                        }
                        if (best2.dropped == 0 && best2.B + best2.b0 == 367 && min(best2.b0, best2.b1) > best_b_c367.load()) {
                            best_b_c367.store(min(best2.b0, best2.b1));
                            improved = true;
                        }
                        if (improved) {
                            vector<int> X_best;
                            for (uint16_t q : UNIQUE_REFS[best2.ref_idx].pts) X_best.push_back(add_vec(q, best2.shift));
                            char buf[300];
                            snprintf(buf, sizeof(buf),
                                     "  [NEW BEST q=2] ci=%d (cav=%zu): B=%d, b=(%d,%d), c=%d(drop=%d), N=%d, X0=%d, X1=%d => card10=%llu (rate=%.8f)%s",
                                     ci, cav.size(), best2.B, best2.b0, best2.b1,
                                     best2.N + best2.X0 + best2.X1, best2.dropped, best2.N, best2.X0, best2.X1,
                                     (unsigned long long)best2.card10, pow((double)best2.card10, 0.1),
                                     best2.card10 >= TARGET_D10 ? " *** WORLD RECORD HIT ***" : "");
                            log_msg(buf);
                            save_witness("best_q2_witness.json", B2, {P0_2, P1_2}, X_best, buf);
                        }
                    }
                }
            }

            // Evaluate q=3 LB-AC4 if P2 is good!
            if ((int)P2.size() >= b0 - 2 && P2 != P0 && P2 != P1) {
                // Strip common triple intersection P0 ∩ P1 ∩ P2 back into B!
                unordered_set<int> s0(P0.begin(), P0.end()), s1(P1.begin(), P1.end()), s2(P2.begin(), P2.end());
                vector<int> B3 = B, Q0, Q1, Q2;
                for (int v : P0) if (s1.count(v) && s2.count(v)) B3.push_back(v); else Q0.push_back(v);
                for (int v : P1) if (!(s0.count(v) && s2.count(v))) Q1.push_back(v);
                for (int v : P2) if (!(s0.count(v) && s1.count(v))) Q2.push_back(v);

                if (Q0.size() >= 10 && Q1.size() >= 8 && Q2.size() >= 8) {
                    uint8_t m0[N5] = {0}, m1[N5] = {0}, m2[N5] = {0};
                    for (int v : Q0) for (int k = 0; k < DEG5; k++) m0[NBR[v][k]] = 1;
                    for (int v : Q1) for (int k = 0; k < DEG5; k++) m1[NBR[v][k]] = 1;
                    for (int v : Q2) for (int k = 0; k < DEG5; k++) m2[NBR[v][k]] = 1;
                    vector<uint16_t> bad3, bad2;
                    for (int v = 0; v < N5; v++) {
                        int c = m0[v] + m1[v] + m2[v];
                        if (c == 3) bad3.push_back((uint16_t)v);
                        else if (c == 2) bad2.push_back((uint16_t)v);
                    }
                    int bs[3] = {(int)Q0.size(), (int)Q1.size(), (int)Q2.size()};
                    Q3Score best3;
                    vector<uint32_t> pen(N5);
                    for (int ri = 0; ri < (int)UNIQUE_REFS.size(); ri++) {
                        const auto &Q = UNIQUE_REFS[ri].pts;
                        fill(pen.begin(), pen.end(), 0);
                        for (uint16_t u : bad3) for (uint16_t q : Q) pen[sub_vec(u, q)] += 8;
                        for (uint16_t u : bad2) for (uint16_t q : Q) pen[sub_vec(u, q)] += 1;
                        uint32_t mn = 1000000000U;
                        for (int t = 0; t < N5; t++) if (pen[t] < mn) mn = pen[t];
                        for (int t = 0; t < N5; t++) {
                            if (pen[t] <= mn + 1) {
                                Q3Score sc = eval_q3_exact((int)B3.size(), bs, m0, m1, m2, Q, t);
                                sc.ref_idx = ri;
                                if (sc.card15 > best3.card15) best3 = sc;
                            }
                        }
                    }
                    if (best3.card15 > best_q3_card.load()) {
                        #pragma omp critical
                        {
                            if (best3.card15 > best_q3_card.load()) {
                                best_q3_card.store(best3.card15);
                                vector<int> X_best;
                                for (uint16_t q : UNIQUE_REFS[best3.ref_idx].pts) X_best.push_back(add_vec(q, best3.shift));
                                char buf[320];
                                snprintf(buf, sizeof(buf),
                                         "  [NEW BEST q=3 LB-AC4] ci=%d (cav=%zu): B=%d, b=(%d,%d,%d), N=%d, D1=%d, D2=%d, drop3=%d => card15=%llu (rate=%.8f)%s",
                                         ci, cav.size(), best3.B, best3.b[0], best3.b[1], best3.b[2],
                                         best3.N, best3.D1, best3.D2, best3.dropped3,
                                         (unsigned long long)best3.card15, pow((double)best3.card15, 1.0 / 15.0),
                                         best3.card15 >= TARGET_D15 ? " *** WORLD RECORD HIT ***" : "");
                                log_msg(buf);
                                save_witness("best_q3_witness.json", B3, {Q0, Q1, Q2}, X_best, buf);
                            }
                        }
                    }
                }
            }

            int dc = ++done_cnt;
            if (dc % 100 == 0 || dc == (int)cutouts.size()) {
                log_msg("  [Strike 2 progress] " + to_string(dc) + "/" + to_string(cutouts.size()) +
                        " cutouts | best_q2=" + to_string(best_q2_card.load()) +
                        " | best_q3=" + to_string(best_q3_card.load()) +
                        " | best_b(c=367)=" + to_string(best_b_c367.load()));
            }
        }
    }

    double tot_s = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
    log_msg("=== Strikes 1 & 2 Finished in " + to_string(tot_s) + "s ===");
    return 0;
}
