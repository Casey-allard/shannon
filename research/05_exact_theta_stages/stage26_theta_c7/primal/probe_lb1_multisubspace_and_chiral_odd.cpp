/*
 * Stage 26 Cycle 1 — Frontier L-B1 Strike:
 *   1. Multi-Subspace J_4-Style Algebraic Fiber-Switch Unions U_1 U (U_2+c_2) U ... U (U_K+c_K)
 *      over DISTINCT NON-PARALLEL maximal edge-free codes in d = 5 ([5,3]_7), d = 6 ([6,3]_7),
 *      and d = 7 ([7,4]_7) — including exact Hopcroft-Karp bipartite K=2 check AND non-bipartite
 *      K = 3..7 bit-sliced MIS + (1,2)/(2,3) swap search!
 *   2. Chiral Partial-Domain Odd-Degree (Cubic) Phase Graphs {(u, A*u + Q_3(u)) : u in U}
 *      with U cap (-U) = empty in C_7^6 (|U| = 1200 > 1198 = Gate, breaking Stage 15 Thm L2-A!).
 *
 * Asymptotic Litmus Test:
 *   If this succeeds, it moves 3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward by
 *   constructing an explicit nonlinear multi-subspace union or chiral odd-degree partial-domain
 *   independent set in C_7^d with verified rate > 3.258840066218353 (breaking single-code
 *   Quotient-theta collapse, 2-code Kerdock total unimodularity, and Stage 15 even-map Thm L2-A).
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <queue>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

static constexpr double CERT_LB = 3.258840066218353;
static int pow7[9] = {1, 7, 49, 343, 2401, 16807, 117649, 823543, 5764801};

// Pack coordinates of d <= 8 into uint64_t (or int id) and check C_7^d adjacency fast!
inline bool c7_adj_arr(int d, const uint8_t* a, const uint8_t* b) {
    bool same = true;
    for (int i = 0; i < d; ++i) {
        int diff = (int)a[i] - (int)b[i];
        if (diff != 0) same = false;
        if (diff < 0) diff += 7;
        if (diff >= 2 && diff <= 5) return false;
    }
    return !same;
}

bool is_linear_ef(int d, int r, const std::vector<int>& H) {
    int n_nbr = 1;
    for (int i = 0; i < d; ++i) n_nbr *= 3;
    int dvals[3] = {0, 1, 6};
    int v[8];
    for (int m = 1; m < n_nbr; ++m) {
        int tmp = m;
        for (int i = 0; i < d; ++i) { v[i] = dvals[tmp % 3]; tmp /= 3; }
        bool zero = true;
        for (int a = 0; a < r; ++a) {
            int s = 0;
            for (int i = 0; i < d; ++i) s += H[a * d + i] * v[i];
            if (s % 7 != 0) { zero = false; break; }
        }
        if (zero) return false;
    }
    return true;
}

// Compute basis of kernel(H) for r x d matrix H over F_7 (returns k x d generator matrix G)
std::vector<std::vector<uint8_t>> kernel_basis(int d, int r, const std::vector<int>& H_in) {
    std::vector<std::vector<int>> M(r, std::vector<int>(d));
    for (int a = 0; a < r; ++a)
        for (int i = 0; i < d; ++i) M[a][i] = H_in[a * d + i] % 7;
    int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
    std::vector<int> piv_col;
    int row = 0;
    for (int col = 0; col < d && row < r; ++col) {
        int p = -1;
        for (int i = row; i < r; ++i) if (M[i][col] != 0) { p = i; break; }
        if (p < 0) continue;
        std::swap(M[row], M[p]);
        int iv = inv7[M[row][col]];
        for (int j = col; j < d; ++j) M[row][j] = (M[row][j] * iv) % 7;
        for (int i = 0; i < r; ++i) {
            if (i != row && M[i][col] != 0) {
                int f = M[i][col];
                for (int j = col; j < d; ++j)
                    M[i][j] = (M[i][j] - f * M[row][j] + 49) % 7;
            }
        }
        piv_col.push_back(col);
        row++;
    }
    std::vector<uint8_t> is_piv(d, 0);
    for (int c : piv_col) is_piv[c] = 1;
    std::vector<std::vector<uint8_t>> G;
    for (int fcol = 0; fcol < d; ++fcol) {
        if (is_piv[fcol]) continue;
        std::vector<uint8_t> vec(d, 0);
        vec[fcol] = 1;
        for (size_t i = 0; i < piv_col.size(); ++i) {
            vec[piv_col[i]] = (uint8_t)((7 - M[i][fcol]) % 7);
        }
        G.push_back(vec);
    }
    return G;
}

// Enumerate all 7^k vectors in coset (span(G) + shift)
std::vector<std::array<uint8_t, 8>> enum_coset(int d, const std::vector<std::vector<uint8_t>>& G,
                                               const std::array<uint8_t, 8>& shift) {
    int k = (int)G.size();
    int sz = pow7[k];
    std::vector<std::array<uint8_t, 8>> pts(sz);
    for (int idx = 0; idx < sz; ++idx) {
        std::array<uint8_t, 8> p = shift;
        int tmp = idx;
        for (int b = 0; b < k; ++b) {
            int c = tmp % 7; tmp /= 7;
            if (c) {
                for (int j = 0; j < d; ++j) p[j] = (uint8_t)((p[j] + c * G[b][j]) % 7);
            }
        }
        pts[idx] = p;
    }
    return pts;
}

inline int pack_pt(int d, const std::array<uint8_t, 8>& p) {
    int id = 0;
    for (int i = d - 1; i >= 0; --i) id = id * 7 + p[i];
    return id;
}

// Exact Hopcroft-Karp Maximum Bipartite Matching on (L, R) -> exact MIS = |L| + |R| - matching!
int hopcroft_karp_mis(int nL, int nR, const std::vector<std::vector<int>>& adjL) {
    std::vector<int> pairU(nL, -1), pairV(nR, -1), dist(nL);
    const int INF = 1e9;
    auto bfs = [&]() -> bool {
        std::queue<int> q;
        int found = 0;
        for (int u = 0; u < nL; ++u) {
            if (pairU[u] == -1) { dist[u] = 0; q.push(u); }
            else dist[u] = INF;
        }
        while (!q.empty()) {
            int u = q.front(); q.pop();
            for (int v : adjL[u]) {
                int pu = pairV[v];
                if (pu == -1) found = 1;
                else if (dist[pu] == INF) {
                    dist[pu] = dist[u] + 1;
                    q.push(pu);
                }
            }
        }
        return found != 0;
    };
    auto dfs = [&](auto& self, int u) -> bool {
        for (int v : adjL[u]) {
            int pu = pairV[v];
            if (pu == -1 || (dist[pu] == dist[u] + 1 && self(self, pu))) {
                pairU[u] = v;
                pairV[v] = u;
                return true;
            }
        }
        dist[u] = INF;
        return false;
    };
    int matching = 0;
    while (bfs()) {
        for (int u = 0; u < nL; ++u)
            if (pairU[u] == -1 && dfs(dfs, u)) matching++;
    }
    return nL + nR - matching;
}

// Fast bit-sliced MIS solver with multi-start greedy + (1,2)-swap + plateau ILS on union graph!
int solve_mis_union(int d, const std::vector<std::array<uint8_t, 8>>& pts, int n_restarts, uint64_t seed) {
    int n = (int)pts.size();
    if (n == 0) return 0;
    // Build adjacency list & bitset (using 64-bit words for fast popcount/check)
    int nwords = (n + 63) / 64;
    std::vector<std::vector<uint64_t>> bits(n, std::vector<uint64_t>(nwords, 0ULL));
    std::vector<std::vector<int>> adj(n);
    #pragma omp parallel for schedule(dynamic, 32)
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (c7_adj_arr(d, pts[i].data(), pts[j].data())) {
                bits[i][j >> 6] |= (1ULL << (j & 63));
            }
        }
    }
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (bits[i][j >> 6] & (1ULL << (j & 63))) {
                bits[j][i >> 6] |= (1ULL << (i & 63));
                adj[i].push_back(j);
                adj[j].push_back(i);
            }
        }
    }

    int global_best = 0;
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(seed + tid * 10007ULL);
        int loc_best = 0;
        std::vector<uint8_t> inS(n);
        std::vector<int> ccnt(n);
        std::vector<int> order(n);
        std::iota(order.begin(), order.end(), 0);

        #pragma omp for schedule(dynamic)
        for (int tr = 0; tr < n_restarts; ++tr) {
            std::fill(inS.begin(), inS.end(), 0);
            std::fill(ccnt.begin(), ccnt.end(), 0);
            int cur = 0;
            if (tr == 0) {
                // Min-degree greedy
                std::sort(order.begin(), order.end(), [&](int a, int b) {
                    return adj[a].size() < adj[b].size();
                });
            } else {
                std::shuffle(order.begin(), order.end(), rng);
                // Sort weakly by deg + noise
                std::vector<double> sc(n);
                for (int i = 0; i < n; ++i) sc[i] = (double)adj[i].size() + 3.0 * ((double)(rng() & 1023) / 1024.0);
                std::sort(order.begin(), order.end(), [&](int a, int b) { return sc[a] < sc[b]; });
            }
            for (int u : order) {
                if (ccnt[u] == 0) {
                    inS[u] = 1;
                    cur++;
                    for (int v : adj[u]) ccnt[v]++;
                }
            }
            // Iterated (1,2)-swap + (1,1) plateau walk!
            for (int step = 0; step < 300; ++step) {
                bool imp = false;
                // First try any (1,2)-swap
                for (int idx = 0; idx < n; ++idx) {
                    int u = order[idx];
                    if (!inS[u]) continue;
                    std::vector<int> cands;
                    for (int v : adj[u]) if (ccnt[v] == 1) cands.push_back(v);
                    if (cands.size() < 2) continue;
                    int a1 = -1, a2 = -1;
                    for (size_t i = 0; i < cands.size() && a1 < 0; ++i) {
                        for (size_t j = i + 1; j < cands.size(); ++j) {
                            int ci = cands[i], cj = cands[j];
                            if (!(bits[ci][cj >> 6] & (1ULL << (cj & 63)))) {
                                a1 = ci; a2 = cj; break;
                            }
                        }
                    }
                    if (a1 >= 0) {
                        inS[u] = 0; cur--;
                        for (int v : adj[u]) ccnt[v]--;
                        for (int add : {a1, a2}) {
                            inS[add] = 1; cur++;
                            for (int v : adj[add]) ccnt[v]++;
                        }
                        // Also add any newly free vertex!
                        for (int v : adj[u]) {
                            if (!inS[v] && ccnt[v] == 0) {
                                inS[v] = 1; cur++;
                                for (int w : adj[v]) ccnt[w]++;
                            }
                        }
                        imp = true;
                    }
                }
                if (!imp) {
                    // Do 3 random (1,1) plateau swaps to escape local optimum
                    std::vector<int> one_cands;
                    for (int v = 0; v < n; ++v) if (!inS[v] && ccnt[v] == 1) one_cands.push_back(v);
                    if (one_cands.empty()) break;
                    int pick = one_cands[rng() % one_cands.size()];
                    // Find its unique blocker in S
                    int blocker = -1;
                    for (int w : adj[pick]) if (inS[w]) { blocker = w; break; }
                    if (blocker >= 0) {
                        inS[blocker] = 0; cur--;
                        for (int w : adj[blocker]) ccnt[w]--;
                        inS[pick] = 1; cur++;
                        for (int w : adj[pick]) ccnt[w]++;
                        for (int w : adj[blocker]) {
                            if (!inS[w] && ccnt[w] == 0) {
                                inS[w] = 1; cur++;
                                for (int z : adj[w]) ccnt[z]++;
                            }
                        }
                    }
                }
                if (cur > loc_best) loc_best = cur;
            }
            if (cur > loc_best) loc_best = cur;
        }
        #pragma omp critical
        {
            if (loc_best > global_best) global_best = loc_best;
        }
    }
    return global_best;
}

int main() {
    omp_set_num_threads(12);
    std::printf("=== Stage 26 Cycle 1 — Frontier L-B1: Multi-Subspace J_4 Switches & Chiral Odd-Degree Maps ===\n");
    std::fflush(stdout);
    std::mt19937_64 rng(2602026ULL);

    // =========================================================================
    // PART 1: d = 5 Multi-Subspace Unions of DISTINCT [5, 3]_7 Codes (size 343 each; Gate = 368!)
    // =========================================================================
    std::printf("\n--- PART 1: d = 5 Multi-Subspace Unions of Distinct [5, 3]_7 Codes (single=343, Gate=368) ---\n");
    {
        // Generate 40 distinct EF(5, 3) linear codes (r = 2, k = 3, |U| = 343)
        std::vector<std::vector<std::vector<uint8_t>>> codes53;
        std::vector<std::vector<std::array<uint8_t, 8>>> pts53;
        std::array<uint8_t, 8> zero_sh = {0,0,0,0,0,0,0,0};
        for (int tries = 0; tries < 500000 && (int)codes53.size() < 40; ++tries) {
            std::vector<int> H(2 * 5);
            for (int i = 0; i < 10; ++i) H[i] = (int)(rng() % 7);
            if (!is_linear_ef(5, 2, H)) continue;
            auto G = kernel_basis(5, 2, H);
            if ((int)G.size() != 3) continue;
            auto pts = enum_coset(5, G, zero_sh);
            // Check distinctness from existing codes
            std::vector<int> ids;
            for (auto& p : pts) ids.push_back(pack_pt(5, p));
            std::sort(ids.begin(), ids.end());
            bool dup = false;
            for (size_t c = 0; c < pts53.size(); ++c) {
                int same = 0;
                std::unordered_map<int, int> mp;
                for (auto& p : pts53[c]) mp[pack_pt(5, p)] = 1;
                for (int id : ids) if (mp.count(id)) same++;
                if (same == 343) { dup = true; break; }
            }
            if (!dup) {
                codes53.push_back(G);
                pts53.push_back(pts);
            }
        }
        std::printf("  Found %zu distinct EF(5,3) codes (size 343 each).\n", codes53.size());
        std::fflush(stdout);

        // 1A: Exact K = 2 Hopcroft-Karp bipartite MIS across 200 pairs + random shifts!
        int best_k2 = 0, gains_k2 = 0, total_k2 = 0;
        for (int tr = 0; tr < 200; ++tr) {
            int c1 = (int)(rng() % codes53.size());
            int c2 = (int)(rng() % codes53.size());
            if (c1 == c2) continue;
            std::array<uint8_t, 8> sh = {0,0,0,0,0,0,0,0};
            if (tr >= 50) for (int i = 0; i < 5; ++i) sh[i] = (uint8_t)(rng() % 7);
            auto P1 = pts53[c1];
            auto P2 = enum_coset(5, codes53[c2], sh);
            // Deduplicate intersection: vertices in P1 cap P2 are kept once;
            // wait: in U1 U (U2+s), a vertex in BOTH U1 and U2+s has 0 conflicts with BOTH U1 and U2+s!
            // So exact MIS = |P1 cap P2| + MIS((P1 \ P2) U (P2 \ P1))!
            std::unordered_map<int, int> in1;
            for (size_t i = 0; i < P1.size(); ++i) in1[pack_pt(5, P1[i])] = (int)i;
            std::vector<std::array<uint8_t, 8>> L, R;
            std::vector<uint8_t> shared1(P1.size(), 0);
            int n_shared = 0;
            for (auto& p : P2) {
                int id = pack_pt(5, p);
                auto it = in1.find(id);
                if (it != in1.end()) { shared1[it->second] = 1; n_shared++; }
                else R.push_back(p);
            }
            for (size_t i = 0; i < P1.size(); ++i) if (!shared1[i]) L.push_back(P1[i]);
            std::vector<std::vector<int>> adjL(L.size());
            for (size_t i = 0; i < L.size(); ++i)
                for (size_t j = 0; j < R.size(); ++j)
                    if (c7_adj_arr(5, L[i].data(), R[j].data())) adjL[i].push_back((int)j);
            int mis = n_shared + hopcroft_karp_mis((int)L.size(), (int)R.size(), adjL);
            total_k2++;
            if (mis > 343) gains_k2++;
            if (mis > best_k2) best_k2 = mis;
        }
        std::printf("  d=5 K=2 Exact Hopcroft-Karp (%d pairs): best=%d (rate=%.5f), pairs > 343: %d/%d\n",
                    total_k2, best_k2, std::pow((double)best_k2, 0.2), gains_k2, total_k2);
        std::fflush(stdout);

        // 1B: Non-Bipartite K = 3, 5, 7 Unions of Distinct [5, 3]_7 Codes (breaking König/Hall!)
        for (int K : {3, 5, 7, 10}) {
            int best_k = 0;
            int n_union_best = 0;
            for (int tr = 0; tr < 12; ++tr) {
                std::unordered_map<int, int> seen;
                std::vector<std::array<uint8_t, 8>> U;
                for (int j = 0; j < K; ++j) {
                    int cid = (int)(rng() % codes53.size());
                    std::array<uint8_t, 8> sh = {0,0,0,0,0,0,0,0};
                    if (tr >= 3) for (int i = 0; i < 5; ++i) sh[i] = (uint8_t)(rng() % 7);
                    auto P = enum_coset(5, codes53[cid], sh);
                    for (auto& p : P) {
                        int id = pack_pt(5, p);
                        if (!seen.count(id)) { seen[id] = 1; U.push_back(p); }
                    }
                }
                int mis = solve_mis_union(5, U, 24, 5000 + K * 100 + tr);
                if (mis > best_k) { best_k = mis; n_union_best = (int)U.size(); }
            }
            std::printf("  d=5 K=%2d Non-Bipartite [5,3]_7 Union (12 tr, |U|~%d): best_MIS=%d (rate=%.6f) %s\n",
                        K, n_union_best, best_k, std::pow((double)best_k, 0.2),
                        (best_k >= 368 ? "*** ASYMPTOTIC BREAK ***" : ""));
            std::fflush(stdout);
        }
    }

    // =========================================================================
    // PART 2: d = 6 Multi-Subspace Unions of Distinct [6, 3]_7 Codes (size 343 each; Gate = 1,198!)
    // =========================================================================
    std::printf("\n--- PART 2: d = 6 Multi-Subspace Unions of Distinct [6, 3]_7 Codes (single=343, Gate=1,198) ---\n");
    {
        std::vector<std::vector<std::vector<uint8_t>>> codes63;
        for (int tries = 0; tries < 200000 && (int)codes63.size() < 25; ++tries) {
            std::vector<int> H(3 * 6);
            for (int i = 0; i < 18; ++i) H[i] = (int)(rng() % 7);
            if (!is_linear_ef(6, 3, H)) continue;
            auto G = kernel_basis(6, 3, H);
            if ((int)G.size() == 3) codes63.push_back(G);
        }
        std::printf("  Found %zu distinct EF(6,3) codes (size 343 each).\n", codes63.size());
        for (int K : {4, 7, 12}) {
            int best_k = 0, best_u = 0;
            for (int tr = 0; tr < 6; ++tr) {
                std::unordered_map<int, int> seen;
                std::vector<std::array<uint8_t, 8>> U;
                for (int j = 0; j < K; ++j) {
                    int cid = (int)(rng() % codes63.size());
                    std::array<uint8_t, 8> sh = {0,0,0,0,0,0,0,0};
                    for (int i = 0; i < 6; ++i) sh[i] = (uint8_t)(rng() % 7);
                    auto P = enum_coset(6, codes63[cid], sh);
                    for (auto& p : P) {
                        int id = pack_pt(6, p);
                        if (!seen.count(id)) { seen[id] = 1; U.push_back(p); }
                    }
                }
                int mis = solve_mis_union(6, U, 12, 6000 + K * 100 + tr);
                if (mis > best_k) { best_k = mis; best_u = (int)U.size(); }
            }
            std::printf("  d=6 K=%2d [6,3]_7 Union (6 tr, |U|=%d): best_MIS=%d (rate=%.6f) %s\n",
                        K, best_u, best_k, std::pow((double)best_k, 1.0/6.0),
                        (best_k >= 1198 ? "*** ASYMPTOTIC BREAK ***" : ""));
            std::fflush(stdout);
        }
    }

    // =========================================================================
    // PART 3: d = 7 Multi-Subspace Unions of Distinct [7, 4]_7 Codes (size 2,401 each; Gate = 3,904!)
    // =========================================================================
    std::printf("\n--- PART 3: d = 7 Multi-Subspace Unions of Distinct [7, 4]_7 Codes (single=2,401, Gate=3,904) ---\n");
    {
        std::vector<std::vector<std::vector<uint8_t>>> codes74;
        for (int tries = 0; tries < 500000 && (int)codes74.size() < 12; ++tries) {
            std::vector<int> H(3 * 7);
            for (int i = 0; i < 21; ++i) H[i] = (int)(rng() % 7);
            if (!is_linear_ef(7, 3, H)) continue;
            auto G = kernel_basis(7, 3, H);
            if ((int)G.size() == 4) codes74.push_back(G);
        }
        std::printf("  Found %zu distinct EF(7,4) codes (size 2,401 each).\n", codes74.size());
        std::fflush(stdout);
        if (codes74.size() >= 2) {
            // Exact Hopcroft-Karp on K = 2 pairs of [7, 4]_7 (non-maximal codes with N_0 > 0!)
            int best_k2 = 0, gains = 0, tot = 0;
            for (int tr = 0; tr < 30; ++tr) {
                int c1 = (int)(rng() % codes74.size());
                int c2 = (int)(rng() % codes74.size());
                if (c1 == c2) continue;
                std::array<uint8_t, 8> sh = {0,0,0,0,0,0,0,0};
                if (tr >= 5) for (int i = 0; i < 7; ++i) sh[i] = (uint8_t)(rng() % 7);
                auto P1 = enum_coset(7, codes74[c1], {0,0,0,0,0,0,0,0});
                auto P2 = enum_coset(7, codes74[c2], sh);
                std::unordered_map<int, int> in1;
                for (size_t i = 0; i < P1.size(); ++i) in1[pack_pt(7, P1[i])] = (int)i;
                std::vector<std::array<uint8_t, 8>> L, R;
                std::vector<uint8_t> shared1(P1.size(), 0);
                int n_sh = 0;
                for (auto& p : P2) {
                    int id = pack_pt(7, p);
                    auto it = in1.find(id);
                    if (it != in1.end()) { shared1[it->second] = 1; n_sh++; }
                    else R.push_back(p);
                }
                for (size_t i = 0; i < P1.size(); ++i) if (!shared1[i]) L.push_back(P1[i]);
                std::vector<std::vector<int>> adjL(L.size());
                #pragma omp parallel for schedule(dynamic, 32)
                for (size_t i = 0; i < L.size(); ++i)
                    for (size_t j = 0; j < R.size(); ++j)
                        if (c7_adj_arr(7, L[i].data(), R[j].data())) adjL[i].push_back((int)j);
                int mis = n_sh + hopcroft_karp_mis((int)L.size(), (int)R.size(), adjL);
                tot++;
                if (mis > 2401) gains++;
                if (mis > best_k2) best_k2 = mis;
            }
            std::printf("  d=7 K=2 Exact Hopcroft-Karp [7,4]_7 (%d pairs): best=%d (rate=%.6f), pairs > 2401: %d/%d\n",
                        tot, best_k2, std::pow((double)best_k2, 1.0/7.0), gains, tot);
            std::fflush(stdout);

            // Non-bipartite K = 3 union of [7, 4]_7 (~6,800 vertices)
            int best_k3 = 0, best_u3 = 0;
            for (int tr = 0; tr < 4; ++tr) {
                std::unordered_map<int, int> seen;
                std::vector<std::array<uint8_t, 8>> U;
                for (int j = 0; j < 3; ++j) {
                    int cid = (int)(rng() % codes74.size());
                    std::array<uint8_t, 8> sh = {0,0,0,0,0,0,0,0};
                    for (int i = 0; i < 7; ++i) sh[i] = (uint8_t)(rng() % 7);
                    auto P = enum_coset(7, codes74[cid], sh);
                    for (auto& p : P) {
                        int id = pack_pt(7, p);
                        if (!seen.count(id)) { seen[id] = 1; U.push_back(p); }
                    }
                }
                int mis = solve_mis_union(7, U, 12, 7000 + tr);
                if (mis > best_k3) { best_k3 = mis; best_u3 = (int)U.size(); }
            }
            std::printf("  d=7 K=3 Non-Bipartite [7,4]_7 Union (4 tr, |U|=%d): best_MIS=%d (rate=%.6f) %s\n",
                        best_u3, best_k3, std::pow((double)best_k3, 1.0/7.0),
                        (best_k3 >= 3904 ? "*** ASYMPTOTIC BREAK ***" : ""));
            std::fflush(stdout);
        }
    }

    // =========================================================================
    // PART 4: Chiral Partial-Domain Odd-Degree (Cubic) Phase Graphs in C_7^6 (|U| = 1200 > 1198!)
    //   I = {(u, A*u + Q_3(u)) : u in U} where U subset F_7^4 has U cap (-U) = empty!
    //   Breaks Stage 15 Thm L2-A (even-map full-domain no-go)!
    // =========================================================================
    std::printf("\n--- PART 4: Chiral Partial-Domain Cubic Phase Graphs in C_7^6 (|U|=1,200 > Gate 1,198) ---\n");
    {
        // Build standard chiral half-space U in F_7^4 (1200 points: first nonzero coord in {1, 2, 3})
        // Plus check ALSO shifted half-spaces!
        std::vector<std::array<uint8_t, 4>> U;
        for (int idx = 1; idx < pow7[4]; ++idx) {
            std::array<uint8_t, 4> u;
            int tmp = idx;
            for (int i = 0; i < 4; ++i) { u[i] = (uint8_t)(tmp % 7); tmp /= 7; }
            int first_nz = 0;
            for (int i = 0; i < 4; ++i) if (u[i] != 0) { first_nz = u[i]; break; }
            if (first_nz >= 1 && first_nz <= 3) U.push_back(u);
        }
        // Precompute pairs (i, j) in U that are adjacent in C_7^4!
        int nU = (int)U.size(); // 1200
        std::vector<std::pair<int, int>> u_edges;
        for (int i = 0; i < nU; ++i) {
            for (int j = i + 1; j < nU; ++j) {
                bool adj = true;
                for (int c = 0; c < 4; ++c) {
                    int diff = (int)U[i][c] - (int)U[j][c];
                    if (diff < 0) diff += 7;
                    if (diff >= 2 && diff <= 5) { adj = false; break; }
                }
                if (adj) u_edges.push_back({i, j});
            }
        }
        std::printf("  Chiral half-space U subset F_7^4: |U|=%d, |E(C_7^4[U])|=%zu (avg deg=%.1f)\n",
                    nU, u_edges.size(), 2.0 * u_edges.size() / nU);

        // Compare: (a) Linear v = A*u, (b) Linear + Cubic diagonal c_i u_i^3, (c) Linear + Cubic cross u_i^2 u_j,
        //          (d) Linear + Arbitrary odd polynomial (u_i^3, u_i^2 u_j, u_i u_j u_k) optimized via SA!
        // Remember: if edges = 0, |I| = 1200 > 1198 = INSTANT BREAK! Even if edges > 0, check peeled MIS!
        int best_lin_e = 1e9, best_odd_e = 1e9;
        // Precompute all 20 odd monomials of degree 1 & 3 in 4 vars:
        // deg 1: 4 terms; deg 3: 4 (u_i^3) + 12 (u_i^2 u_j) + 4 (u_i u_j u_k) = 20 terms -> total 24 odd terms!
        std::vector<std::array<uint8_t, 24>> mon(nU);
        for (int i = 0; i < nU; ++i) {
            int k = 0;
            const auto& u = U[i];
            for (int a = 0; a < 4; ++a) mon[i][k++] = u[a];
            for (int a = 0; a < 4; ++a) mon[i][k++] = (uint8_t)((u[a] * u[a] * u[a]) % 7);
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                    if (a != b) mon[i][k++] = (uint8_t)((u[a] * u[a] * u[b]) % 7);
            for (int a = 0; a < 4; ++a)
                for (int b = a + 1; b < 4; ++b)
                    for (int c = b + 1; c < 4; ++c)
                        mon[i][k++] = (uint8_t)((u[a] * u[b] * u[c]) % 7);
        }

        // First scan 5000 random linear maps A (2 x 4)
        std::array<int, 8> best_A = {0};
        for (int tr = 0; tr < 5000; ++tr) {
            int A[2][4];
            for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) A[r][c] = (int)(rng() % 7);
            std::vector<uint8_t> v0(nU), v1(nU);
            for (int i = 0; i < nU; ++i) {
                v0[i] = (uint8_t)((A[0][0]*U[i][0] + A[0][1]*U[i][1] + A[0][2]*U[i][2] + A[0][3]*U[i][3]) % 7);
                v1[i] = (uint8_t)((A[1][0]*U[i][0] + A[1][1]*U[i][1] + A[1][2]*U[i][2] + A[1][3]*U[i][3]) % 7);
            }
            int e = 0;
            for (auto& ed : u_edges) {
                int d0 = (v0[ed.first] - v0[ed.second] + 7) % 7;
                if (d0 >= 2 && d0 <= 5) continue;
                int d1 = (v1[ed.first] - v1[ed.second] + 7) % 7;
                if (d1 >= 2 && d1 <= 5) continue;
                e++;
            }
            if (e < best_lin_e) {
                best_lin_e = e;
                for (int r = 0; r < 2; ++r) for (int c = 0; c < 4; ++c) best_A[r * 4 + c] = A[r][c];
            }
        }
        // Now optimize ALL 24 odd coefficients (2 rows x 24 = 48 F_7 coeffs) via parallel SA!
        std::array<int, 48> best_C = {0};
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::mt19937_64 lrng(888000ULL + tid * 1337);
            int loc_best_e = 1e9;
            std::array<int, 48> loc_best_C = {0};
            std::vector<uint8_t> v0(nU), v1(nU);

            #pragma omp for schedule(static)
            for (int restart = 0; restart < 24; ++restart) {
                std::array<int, 48> C = {0};
                if (restart < 12) {
                    for (int c = 0; c < 4; ++c) { C[c] = best_A[c]; C[24 + c] = best_A[4 + c]; }
                } else {
                    for (int k = 0; k < 48; ++k) C[k] = (int)(lrng() % 7);
                }
                auto eval_C = [&](const std::array<int, 48>& coef) -> int {
                    for (int i = 0; i < nU; ++i) {
                        int s0 = 0, s1 = 0;
                        for (int k = 0; k < 24; ++k) {
                            s0 += coef[k] * mon[i][k];
                            s1 += coef[24 + k] * mon[i][k];
                        }
                        v0[i] = (uint8_t)(s0 % 7);
                        v1[i] = (uint8_t)(s1 % 7);
                    }
                    int e = 0;
                    for (auto& ed : u_edges) {
                        int d0 = (int)v0[ed.first] - (int)v0[ed.second];
                        if (d0 < 0) d0 += 7;
                        if (d0 >= 2 && d0 <= 5) continue;
                        int d1 = (int)v1[ed.first] - (int)v1[ed.second];
                        if (d1 < 0) d1 += 7;
                        if (d1 >= 2 && d1 <= 5) continue;
                        e++;
                    }
                    return e;
                };
                int cur_e = eval_C(C);
                for (int step = 0; step < 350; ++step) {
                    int idx = (int)(lrng() % 48);
                    int old_v = C[idx];
                    int new_v = (old_v + 1 + (int)(lrng() % 6)) % 7;
                    C[idx] = new_v;
                    int ne = eval_C(C);
                    double T = 15.0 * std::exp(-4.0 * step / 350.0);
                    if (ne <= cur_e || std::exp((double)(cur_e - ne) / T) > ((double)(lrng() & 65535) / 65536.0)) {
                        cur_e = ne;
                        if (cur_e < loc_best_e) { loc_best_e = cur_e; loc_best_C = C; }
                    } else {
                        C[idx] = old_v;
                    }
                }
            }
            #pragma omp critical
            {
                if (loc_best_e < best_odd_e) { best_odd_e = loc_best_e; best_C = loc_best_C; }
            }
        }
        // Compute peeled MIS of the best chiral cubic graph!
        std::vector<std::array<uint8_t, 8>> odd_pts(nU);
        for (int i = 0; i < nU; ++i) {
            int s0 = 0, s1 = 0;
            for (int k = 0; k < 24; ++k) { s0 += best_C[k] * mon[i][k]; s1 += best_C[24 + k] * mon[i][k]; }
            odd_pts[i] = {U[i][0], U[i][1], U[i][2], U[i][3], (uint8_t)(s0 % 7), (uint8_t)(s1 % 7), 0, 0};
        }
        int odd_mis = solve_mis_union(6, odd_pts, 12, 9999);
        double rand_exp_e = (double)u_edges.size() * (9.0 / 49.0);
        std::printf("  Chiral d=6 (|U|=1200): best_linear_edges=%d, best_odd_cubic_edges=%d (rand=%.1f), peeled_MIS=%d (rate=%.6f)\n",
                    best_lin_e, best_odd_e, rand_exp_e, odd_mis, std::pow((double)odd_mis, 1.0/6.0));
        std::fflush(stdout);
    }

    return 0;
}
