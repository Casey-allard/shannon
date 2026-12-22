// Chunk 13 Goal B — Breakout Local Search / Adaptive Conflict-Penalty Tabu + ILS
// for:
//   1. C_7^2 ⊠ K_1 (3,969 verts): hunting |I| >= 91 (LB=90, proved UB=94!)
//   2. C_7^3 ⊠ H_1 (3,087 verts): hunting |I| >= 68..73 (LB=67, proved UB=73 via alpha(C_7^2⊠H_1)=21!)
//
// Algorithm: Dynamic-target k-IS solver using AMTS/BLS (swap/add/drop minimizing E = #edges in S)
// with tabu list + adaptive perturbation kicks! This breaks out of rigid product-IS basins
// (like 10x9 = 90 or 33x2 = 66) where feasible-only SA gets stuck!
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static inline bool c7_cl(int x, int y) { int d = (x - y + 7) % 7; return d <= 1 || d == 6; }
static inline bool c9_cl(int x, int y) { int d = (x - y + 9) % 9; return d <= 1 || d == 8; }
static inline bool h1_cl(int x, int y) { int d = (x - y + 9) % 9; return d == 0 || (d >= 2 && d <= 7); }

static constexpr int NV_K1 = 49 * 81;   // 3969
static constexpr int MAXD_K1 = 188;
static uint16_t ADJ_K1[NV_K1][MAXD_K1];
static int DEG_K1[NV_K1];

static constexpr int NV_C73H1 = 343 * 9; // 3087
static constexpr int MAXD_C73H1 = 188;
static uint16_t ADJ_C73H1[NV_C73H1][MAXD_C73H1];
static int DEG_C73H1[NV_C73H1];

static void init_graphs() {
    for (int u = 0; u < NV_K1; u++) {
        int c1 = u / 81, k1 = u % 81, x1 = c1 / 7, y1 = c1 % 7, a1 = k1 / 9, b1 = k1 % 9;
        int d = 0;
        for (int v = 0; v < NV_K1; v++) {
            if (u == v) continue;
            int c2 = v / 81, k2 = v % 81, x2 = c2 / 7, y2 = c2 % 7, a2 = k2 / 9, b2 = k2 % 9;
            if (c7_cl(x1, x2) && c7_cl(y1, y2) && h1_cl(a1, a2) && c9_cl(b1, b2))
                ADJ_K1[u][d++] = (uint16_t)v;
        }
        DEG_K1[u] = d;
    }
    for (int u = 0; u < NV_C73H1; u++) {
        int c1 = u / 9, h1 = u % 9, x1 = c1 / 49, y1 = (c1 / 7) % 7, z1 = c1 % 7;
        int d = 0;
        for (int v = 0; v < NV_C73H1; v++) {
            if (u == v) continue;
            int c2 = v / 9, h2 = v % 9, x2 = c2 / 49, y2 = (c2 / 7) % 7, z2 = c2 % 7;
            if (c7_cl(x1, x2) && c7_cl(y1, y2) && c7_cl(z1, z2) && h1_cl(h1, h2))
                ADJ_C73H1[u][d++] = (uint16_t)v;
        }
        DEG_C73H1[u] = d;
    }
}

template<int NV, int MAXD>
static bool verify_is(const uint16_t adj[NV][MAXD], const int deg[NV], const vector<int>& verts) {
    uint8_t mark[NV]{};
    for (int u : verts) {
        if (u < 0 || u >= NV || mark[u]) return false;
        mark[u] = 1;
    }
    for (int u : verts)
        for (int i = 0; i < deg[u]; i++)
            if (mark[adj[u][i]]) return false;
    return true;
}

// Fast penalty-based ILS / tabu search for target size K (allows temporary conflicts!)
// Maintains a vertex set S of size EXACTLY K, minimizing E = number of internal edges.
// When E == 0 -> SUCCESS!
template<int NV, int MAXD>
static vector<int> find_k_is_tabu(
    const uint16_t adj[NV][MAXD],
    const int deg[NV],
    int K,
    int max_iters,
    uint64_t seed,
    const vector<int>* warm = nullptr
) {
    mt19937_64 rng(seed);
    uint8_t in_S[NV]{};
    int conf[NV]{}; // number of neighbors in S
    vector<int> S; S.reserve(K + 4);
    int tabu[NV]{};

    auto add_v = [&](int u) {
        in_S[u] = 1; S.push_back(u);
        for (int i = 0; i < deg[u]; i++) conf[adj[u][i]]++;
    };
    auto rem_idx = [&](int idx) {
        int u = S[idx];
        S[idx] = S.back(); S.pop_back();
        in_S[u] = 0;
        for (int i = 0; i < deg[u]; i++) conf[adj[u][i]]--;
        return u;
    };

    // Initialize S of size K: greedy low-conflict + warm
    if (warm) {
        for (int u : *warm) if ((int)S.size() < K && !in_S[u]) add_v(u);
    }
    while ((int)S.size() < K) {
        // pick random vertex among min conflict (sample 64)
        int best_u = -1, best_c = 1e9;
        for (int t = 0; t < 64; t++) {
            int u = int(rng() % NV);
            if (in_S[u]) continue;
            if (conf[u] < best_c) { best_c = conf[u]; best_u = u; }
        }
        if (best_u < 0) {
            for (int u = 0; u < NV; u++) if (!in_S[u]) { best_u = u; break; }
        }
        add_v(best_u);
    }
    int E = 0;
    for (int u : S) E += conf[u];
    E /= 2;
    if (E == 0) return S;

    int best_E = E;
    int no_imp = 0;
    // Fast candidate list of vertices with conf <= 2 (we scan periodically or maintain)
    vector<int> low_c; low_c.reserve(NV);

    for (int it = 1; it <= max_iters; it++) {
        // Pick worst vertex u in S (max conf[u] > 0), tie-break random
        int max_c = 0;
        int n_ties = 0, u_idx = -1;
        for (int i = 0; i < K; i++) {
            int u = S[i];
            int c = conf[u];
            if (c == 0) continue;
            if (tabu[u] > it && c < max_c + 2) continue;
            if (c > max_c) { max_c = c; u_idx = i; n_ties = 1; }
            else if (c == max_c && (rng() % (++n_ties) == 0)) { u_idx = i; }
        }
        if (u_idx < 0) {
            for (int i = 0; i < K; i++) if (conf[S[i]] > 0) { u_idx = i; break; }
        }
        int u = S[u_idx];
        int cu = conf[u];

        // Temporarily remove u
        rem_idx(u_idx);
        E -= cu;

        // Find best replacement v not in S (not equal to u, preferring non-tabu) with minimum conf[v]!
        // Speed trick: first scan all neighbors of u if we expect a swap, OR scan vertices with conf==0/1!
        // With NV <= 3969, scanning a full array of 3969 bytes is ~1.5 microseconds, super fast!
        int best_v = -1, best_cv = 1e9;
        int v_ties = 0;
        // Start from random offset for diversity
        int off = int(rng() % NV);
        for (int k = 0; k < NV; k++) {
            int v = off + k; if (v >= NV) v -= NV;
            if (in_S[v] || v == u) continue;
            int cv = conf[v];
            if (cv > best_cv) continue;
            bool is_tabu = (tabu[v] > it);
            // Aspiration: allow tabu if E + cv == 0 or E + cv < best_E
            if (is_tabu && E + cv >= best_E) continue;
            if (cv < best_cv) {
                best_cv = cv; best_v = v; v_ties = 1;
                if (best_cv == 0 && E == 0) break;
            } else if (cv == best_cv && (rng() % (++v_ties) == 0)) {
                best_v = v;
            }
        }
        if (best_v < 0) { best_v = u; best_cv = conf[u]; }
        add_v(best_v);
        E += best_cv;
        tabu[u] = it + 8 + int(rng() % 12);

        if (E == 0) return S;
        if (E < best_E) { best_E = E; no_imp = 0; }
        else {
            no_imp++;
            // Breakout kick if stalled!
            if (no_imp >= 4000) {
                no_imp = 0;
                int kick = 2 + int(rng() % 4);
                for (int kk = 0; kk < kick; kk++) {
                    int idx = int(rng() % K);
                    int uu = rem_idx(idx);
                    E -= conf[uu];
                    // Pick random vertex with conf <= 2 (or random)
                    int vv = -1;
                    for (int tr = 0; tr < 40; tr++) {
                        int cand = int(rng() % NV);
                        if (!in_S[cand] && cand != uu && conf[cand] <= 1) { vv = cand; break; }
                    }
                    if (vv < 0) {
                        for (int tr = 0; tr < 40; tr++) {
                            int cand = int(rng() % NV);
                            if (!in_S[cand] && cand != uu) { vv = cand; break; }
                        }
                    }
                    add_v(vv);
                    E += conf[vv];
                }
                if (E == 0) return S;
            }
        }
    }
    return {};
}

// Fast greedy+SA finder for weighted/unweighted C_7^2 ⊠ K_1 from skewed product warm starts!
static vector<int> prod_90() {
    vector<pair<int,int>> pts = {{0,0},{0,5},{1,2},{2,0},{2,5},{3,3},{4,1},{4,6},{5,4},{6,2}};
    vector<int> v;
    for (auto [x, y] : pts) for (int a = 0; a < 9; a++) v.push_back((x * 7 + y) * 81 + a * 9 + a);
    return v;
}

static vector<int> sample_c73_33() {
    // Verified 33-IS from C_7^3: quick greedy
    static uint16_t A3[343][26];
    static int D3[343];
    for (int u = 0; u < 343; u++) {
        int x1 = u / 49, y1 = (u / 7) % 7, z1 = u % 7, d = 0;
        for (int v = 0; v < 343; v++) {
            if (u == v) continue;
            int x2 = v / 49, y2 = (v / 7) % 7, z2 = v % 7;
            if (c7_cl(x1, x2) && c7_cl(y1, y2) && c7_cl(z1, z2)) A3[u][d++] = (uint16_t)v;
        }
        D3[u] = d;
    }
    return find_k_is_tabu<343, 26>(A3, D3, 33, 500000, 0xC73BEEF);
}

static string vec_json(const vector<int>& v) {
    ostringstream o; o << "[";
    for (size_t i = 0; i < v.size(); i++) { if (i) o << ","; o << v[i]; }
    o << "]"; return o.str();
}

static vector<int> hist_mod(const vector<int>& v, int m) {
    vector<int> h(m, 0);
    for (int x : v) h[x % m]++;
    return h;
}

int main(int argc, char** argv) {
    string out_json = (argc > 1) ? argv[1] : "tabu_ils_out.json";
    auto t0 = chrono::steady_clock::now();
    init_graphs();
    cout << "Init done. Running BLS/Tabu search (6 threads)..." << endl;

    const int n_threads = 6;
    mutex mtx;

    // ===== 1. C_7^3 ⊠ H_1: push from 67 -> 68, 69, 70, 71, 72, 73! =====
    cout << "\n=== 1. C_7^3 ⊠ H_1 (3,087 verts; proved UB=73, u_H threshold=72) ===" << endl;
    auto c33 = sample_c73_33();
    vector<int> p66;
    for (int c : c33) { p66.push_back(c * 9 + 0); p66.push_back(c * 9 + 1); }

    vector<pair<int, vector<int>>> c73_hits;
    int c73_best = 67;
    for (int K : {68, 69, 70, 71, 72}) {
        vector<int> hit;
        atomic_flag done = ATOMIC_FLAG_INIT;
        int n_tr = (K <= 69) ? 18 : 24;
        int iters = (K <= 69) ? 120000 : 180000;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) ths.emplace_back([&, tid]() {
            for (int tr = tid; tr < n_tr; tr += n_threads) {
                if (done.test()) return;
                const vector<int>* w = (tr % 3 == 0) ? &p66 : nullptr;
                auto sol = find_k_is_tabu<NV_C73H1, MAXD_C73H1>(ADJ_C73H1, DEG_C73H1, K, iters, 0x730000ULL + K * 9973ULL + tr * 131ULL, w);
                if (!sol.empty()) {
                    lock_guard<mutex> lk(mtx);
                    if (hit.empty()) {
                        hit = std::move(sol);
                        done.test_and_set();
                    }
                    return;
                }
            }
        });
        for (auto& th : ths) th.join();
        if (!hit.empty()) {
            if (!verify_is<NV_C73H1, MAXD_C73H1>(ADJ_C73H1, DEG_C73H1, hit) || (int)hit.size() != K) {
                cerr << "BUG: c73h1 hit failed verify!\n"; return 1;
            }
            sort(hit.begin(), hit.end());
            c73_best = K;
            cout << "  >>> FOUND C_7^3 ⊠ H_1 |I|=" << K << "! m=" << vec_json(hist_mod(hit, 9)) << endl;
            c73_hits.push_back({K, std::move(hit)});
        } else {
            cout << "  [K=" << K << "] no hit in " << n_tr << " x " << iters << " tabu iters." << endl;
            if (K >= 70) break; // don't spend forever on impossible K if K-1 already missed
        }
    }

    // ===== 2. C_7^2 ⊠ K_1: push from 90 -> 91, 92, 93, 94! =====
    cout << "\n=== 2. C_7^2 ⊠ K_1 (3,969 verts; LB=90, proved UB=94) ===" << endl;
    auto p90 = prod_90();
    vector<pair<int, vector<int>>> k1_hits;
    int k1_best = 90;
    for (int K : {91, 92, 93, 94}) {
        vector<int> hit;
        atomic_flag done = ATOMIC_FLAG_INIT;
        int n_tr = (K <= 92) ? 24 : 18;
        int iters = (K <= 92) ? 150000 : 120000;
        vector<thread> ths;
        for (int tid = 0; tid < n_threads; tid++) ths.emplace_back([&, tid]() {
            for (int tr = tid; tr < n_tr; tr += n_threads) {
                if (done.test()) return;
                const vector<int>* w = (tr % 2 == 0) ? &p90 : nullptr;
                auto sol = find_k_is_tabu<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, K, iters, 0x910000ULL + K * 9973ULL + tr * 131ULL, w);
                if (!sol.empty()) {
                    lock_guard<mutex> lk(mtx);
                    if (hit.empty()) {
                        hit = std::move(sol);
                        done.test_and_set();
                    }
                    return;
                }
            }
        });
        for (auto& th : ths) th.join();
        if (!hit.empty()) {
            if (!verify_is<NV_K1, MAXD_K1>(ADJ_K1, DEG_K1, hit) || (int)hit.size() != K) {
                cerr << "BUG: k1 hit failed verify!\n"; return 1;
            }
            sort(hit.begin(), hit.end());
            k1_best = K;
            cout << "  >>> FOUND C_7^2 ⊠ K_1 |I|=" << K << "!!" << endl;
            k1_hits.push_back({K, std::move(hit)});
        } else {
            cout << "  [K=" << K << "] no hit in " << n_tr << " x " << iters << " tabu iters." << endl;
            if (K >= 92) break;
        }
    }

    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    ofstream jf(out_json);
    jf << "{\n  \"elapsed_sec\": " << fixed << setprecision(3) << el << ",\n"
       << "  \"c73_h1_best\": " << c73_best << ",\n"
       << "  \"c73_h1_hits\": [\n";
    for (size_t i = 0; i < c73_hits.size(); i++) {
        jf << "    {\"size\": " << c73_hits[i].first
           << ", \"m\": " << vec_json(hist_mod(c73_hits[i].second, 9))
           << ", \"verts\": " << vec_json(c73_hits[i].second) << "}"
           << (i + 1 < c73_hits.size() ? "," : "") << "\n";
    }
    jf << "  ],\n  \"c72_k1_best\": " << k1_best << ",\n"
       << "  \"c72_k1_hits\": [\n";
    for (size_t i = 0; i < k1_hits.size(); i++) {
        jf << "    {\"size\": " << k1_hits[i].first
           << ", \"verts\": " << vec_json(k1_hits[i].second) << "}"
           << (i + 1 < k1_hits.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    cout << "Saved " << out_json << " in " << el << " s" << endl;
    return 0;
}
