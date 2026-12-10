/*
 * Stage 26 Fused Cycle 6 — Probe P1b (C++ Engine):
 * Deep Search for alpha(Q_pure) (Gate >= 12) and alpha(Q_pure^{box 2}) (Gate >= 130 => 3.25972)
 * on Frobenius pi_3-coupled and dense shared-C0 [7,3]_7 multi-subspace quotients.
 *
 * Mandatory Asymptotic Litmus Test:
 * "If this succeeds, it moves the certified asymptotic corridor
 *  3.258840750759 < Theta(C_7) <= 3.317667207395 upward directly via a verified
 *  independent set of size >= 12 in Q_pure (rate 3.2836) or >= 130 in Q_pure^{box 2}
 *  (rate 3.25972 > 3.258840750759) lifting to C_7^{box 7} / C_7^{box 14}."
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static inline int mod7(int x) { x %= 7; return x < 0 ? x + 7 : x; }

static bool parity_check(int d, int k, const int G_in[4][7], int H[7][7]) {
    int r = d - k;
    int M[4][7];
    for (int i = 0; i < k; ++i) for (int j = 0; j < d; ++j) M[i][j] = mod7(G_in[i][j]);
    static const int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
    int piv[4], row = 0;
    bool is_p[7] = {};
    for (int col = 0; col < d && row < k; ++col) {
        int sel = -1;
        for (int i = row; i < k; ++i) if (M[i][col] != 0) { sel = i; break; }
        if (sel < 0) continue;
        for (int j = 0; j < d; ++j) std::swap(M[row][j], M[sel][j]);
        int iv = inv7[M[row][col]];
        for (int j = 0; j < d; ++j) M[row][j] = (M[row][j] * iv) % 7;
        for (int i = 0; i < k; ++i) if (i != row && M[i][col]) {
            int f = M[i][col];
            for (int j = 0; j < d; ++j) M[i][j] = mod7(M[i][j] - f * M[row][j]);
        }
        piv[row] = col; is_p[col] = true; row++;
    }
    if (row < k) return false;
    int fc[7], nf = 0;
    for (int j = 0; j < d; ++j) if (!is_p[j]) fc[nf++] = j;
    for (int a = 0; a < r; ++a) {
        for (int j = 0; j < d; ++j) H[a][j] = 0;
        H[a][fc[a]] = 1;
        for (int i = 0; i < k; ++i) H[a][piv[i]] = mod7(-M[i][fc[a]]);
    }
    return true;
}

struct MultiSubspaceQ {
    std::string name;
    int K; // # subspaces (<= 6)
    int C0[2][7];
    int exts[6][7];
    // Represent every coset of U_a by a canonical shift vector in F_7^7 (2401 cosets per a):
    // Even cleaner: project into Q0 = F_7^7 / C0 ~= F_7^5 (16807 pts)!
    // Wait: we only need the exact 7-vector rep[a][s] (s in 0..2400) AND the parity-check matrix
    // H_ab ((7 - dim(U_a+U_b)) x 7) + hit_ab[] lookup table!
    // For a == b: dim = 3, r = 4 (2401 syndromes), hit_aa[2401]
    // For a != b: dim = 4, r = 3 (343 syndromes), hit_ab[343]
    int rep[6][2401][7];
    int H_aa[6][4][7];
    uint8_t hit_aa[6][2401];
    int H_ab[6][6][3][7];
    uint8_t hit_ab[6][6][343];
    // Precompute fast syndrome of every rep[a][s] under H_ab[a][b]!
    // Wait: rep[a][s] under H_aa[a] is just s!
    // Under H_ab[a][b] (3 rows): syn_ab[a][b][s] in 0..342!
    uint16_t syn_ab[6][6][2401];
    uint16_t sub_343[343][343];
    int n0_aa[6];
    int n0_ab[6][6];

    inline bool are_non_adj(int a, int s1, int b, int s2) const {
        if (a == b) {
            // diff = s1 - s2 in F_7^4
            int t1 = s1, t2 = s2;
            int d3 = (t1 % 7) - (t2 % 7); if (d3 < 0) d3 += 7; t1 /= 7; t2 /= 7;
            int d2 = (t1 % 7) - (t2 % 7); if (d2 < 0) d2 += 7; t1 /= 7; t2 /= 7;
            int d1 = (t1 % 7) - (t2 % 7); if (d1 < 0) d1 += 7; t1 /= 7; t2 /= 7;
            int d0 = t1 - t2; if (d0 < 0) d0 += 7;
            int df = ((d0 * 7 + d1) * 7 + d2) * 7 + d3;
            return hit_aa[a][df] == 0;
        } else {
            // diff = syn_ab[a][b][s1] - syn_ab[b][a][s2]? WAIT: must use the SAME matrix H_ab[min][max]!
            int lo = std::min(a, b), hi = std::max(a, b);
            int y1 = syn_ab[a][b][s1]; // H_ab[lo][hi] @ rep[a][s1]
            int y2 = syn_ab[b][a][s2]; // H_ab[lo][hi] @ rep[b][s2]
            int df = sub_343[y1][y2];
            return hit_ab[lo][hi][df] == 0;
        }
    }
};

static void build_multi_q(MultiSubspaceQ& Q) {
    // Build sub_343 table
    for (int a = 0; a < 343; ++a) {
        int a0 = a / 49, a1 = (a / 7) % 7, a2 = a % 7;
        for (int b = 0; b < 343; ++b) {
            int b0 = b / 49, b1 = (b / 7) % 7, b2 = b % 7;
            Q.sub_343[a][b] = (uint16_t)(mod7(a0 - b0) * 49 + mod7(a1 - b1) * 7 + mod7(a2 - b2));
        }
    }

    // Build 3^7 edge ball once
    std::vector<std::array<int8_t, 7>> ball7(2187);
    for (int m = 0; m < 2187; ++m) {
        int t = m;
        for (int j = 6; j >= 0; --j) { ball7[m][j] = (int8_t)((t % 3) - 1); t /= 3; }
    }

    // For each a: build H_aa, hit_aa, and canonical reps[a][0..2400] with H_aa @ rep[a][s] == s!
    for (int a = 0; a < Q.K; ++a) {
        int G[4][7];
        for (int i = 0; i < 2; ++i) for (int j = 0; j < 7; ++j) G[i][j] = Q.C0[i][j];
        for (int j = 0; j < 7; ++j) G[2][j] = Q.exts[a][j];

        // Find free columns matching parity_check
        int M[4][7];
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 7; ++j) M[i][j] = mod7(G[i][j]);
        static const int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
        bool is_p[7] = {};
        int row = 0;
        for (int col = 0; col < 7 && row < 3; ++col) {
            int sel = -1;
            for (int i = row; i < 3; ++i) if (M[i][col] != 0) { sel = i; break; }
            if (sel < 0) continue;
            for (int j = 0; j < 7; ++j) std::swap(M[row][j], M[sel][j]);
            int iv = inv7[M[row][col]];
            for (int j = 0; j < 7; ++j) M[row][j] = (M[row][j] * iv) % 7;
            for (int i = 0; i < 3; ++i) if (i != row && M[i][col]) {
                int f = M[i][col];
                for (int j = 0; j < 7; ++j) M[i][j] = mod7(M[i][j] - f * M[row][j]);
            }
            is_p[col] = true; row++;
        }
        int fc[4], nf = 0;
        for (int j = 0; j < 7; ++j) if (!is_p[j]) fc[nf++] = j;

        int Htmp[7][7];
        parity_check(7, 3, G, Htmp);
        for (int r = 0; r < 4; ++r) for (int j = 0; j < 7; ++j) Q.H_aa[a][r][j] = Htmp[r][j];

        // Since H_aa[:, fc] == I_4, setting rep[fc[r]] = digit_r and other coords 0 gives H_aa @ rep == s!
        for (int s = 0; s < 2401; ++s) {
            for (int j = 0; j < 7; ++j) Q.rep[a][s][j] = 0;
            int t = s;
            for (int r = 3; r >= 0; --r) { Q.rep[a][s][fc[r]] = t % 7; t /= 7; }
        }

        std::memset(Q.hit_aa[a], 0, 2401);
        for (const auto& e : ball7) {
            int sid = 0;
            for (int r = 0; r < 4; ++r) {
                int v = 0;
                for (int j = 0; j < 7; ++j) v += Q.H_aa[a][r][j] * e[j];
                sid = sid * 7 + mod7(v);
            }
            Q.hit_aa[a][sid] = 1;
        }
        int n0 = 0;
        for (int s = 0; s < 2401; ++s) if (!Q.hit_aa[a][s]) n0++;
        Q.n0_aa[a] = n0;
    }

    // For each pair a < b: build H_ab[a][b], hit_ab[a][b], and syn_ab[a][b][s] & syn_ab[b][a][s]
    for (int a = 0; a < Q.K; ++a) {
        for (int b = a + 1; b < Q.K; ++b) {
            int G[4][7];
            for (int i = 0; i < 2; ++i) for (int j = 0; j < 7; ++j) G[i][j] = Q.C0[i][j];
            for (int j = 0; j < 7; ++j) { G[2][j] = Q.exts[a][j]; G[3][j] = Q.exts[b][j]; }
            int Htmp[7][7];
            bool ok = parity_check(7, 4, G, Htmp);
            if (!ok) { std::fprintf(stderr, "FATAL: dim(U_a+U_b) != 4!\n"); std::exit(1); }
            for (int r = 0; r < 3; ++r) for (int j = 0; j < 7; ++j) Q.H_ab[a][b][r][j] = Htmp[r][j];

            std::memset(Q.hit_ab[a][b], 0, 343);
            for (const auto& e : ball7) {
                int sid = 0;
                for (int r = 0; r < 3; ++r) {
                    int v = 0;
                    for (int j = 0; j < 7; ++j) v += Q.H_ab[a][b][r][j] * e[j];
                    sid = sid * 7 + mod7(v);
                }
                Q.hit_ab[a][b][sid] = 1;
            }
            int n0 = 0;
            for (int s = 0; s < 343; ++s) if (!Q.hit_ab[a][b][s]) n0++;
            Q.n0_ab[a][b] = Q.n0_ab[b][a] = n0;

            // Precompute syndromes of rep[a][s] and rep[b][s] under H_ab[a][b]
            for (int s = 0; s < 2401; ++s) {
                int sa = 0, sb = 0;
                for (int r = 0; r < 3; ++r) {
                    int va = 0, vb = 0;
                    for (int j = 0; j < 7; ++j) {
                        va += Q.H_ab[a][b][r][j] * Q.rep[a][s][j];
                        vb += Q.H_ab[a][b][r][j] * Q.rep[b][s][j];
                    }
                    sa = sa * 7 + mod7(va);
                    sb = sb * 7 + mod7(vb);
                }
                Q.syn_ab[a][b][s] = (uint16_t)sa;
                Q.syn_ab[b][a][s] = (uint16_t)sb;
            }
        }
    }
}

// Fast exact alpha(Q_pure) search (fixing anchor (a0, 0) for each a0, searching complement clique!)
static std::vector<std::pair<int, int>> search_alpha_Q(const MultiSubspaceQ& Q, int& best_single_a) {
    best_single_a = 1;
    std::vector<std::pair<int, int>> best_multi = {{0, 0}};

    // 1. Single-subspace alpha(Q(U_0)) baseline
    {
        std::vector<int> nn0;
        for (int s = 1; s < 2401; ++s) if (Q.hit_aa[0][s] == 0) nn0.push_back(s);
        std::mt19937 rng(42);
        for (int tr = 0; tr < 80; ++tr) {
            std::shuffle(nn0.begin(), nn0.end(), rng);
            std::vector<int> cur = {0};
            for (int s : nn0) {
                bool ok = true;
                for (int x : cur) if (!Q.are_non_adj(0, s, 0, x)) { ok = false; break; }
                if (ok) cur.push_back(s);
            }
            if ((int)cur.size() > best_single_a) best_single_a = (int)cur.size();
        }
    }

    // 2. Multi-subspace Q_pure alpha (anchor (0, 0) + all non-neighbors across ALL K subspaces!)
    std::vector<std::pair<int, int>> cands;
    for (int b = 0; b < Q.K; ++b) {
        for (int s = 0; s < 2401; ++s) {
            if (b == 0 && s == 0) continue;
            if (Q.are_non_adj(0, 0, b, s)) cands.push_back({b, s});
        }
    }

    #pragma omp parallel
    {
        std::mt19937_64 rng(20261210ULL + 997 * omp_get_thread_num());
        std::vector<std::pair<int, int>> local_best = {{0, 0}};
        std::vector<int> ord(cands.size());
        std::iota(ord.begin(), ord.end(), 0);

        #pragma omp for schedule(dynamic)
        for (int tr = 0; tr < 240; ++tr) {
            std::shuffle(ord.begin(), ord.end(), rng);
            std::vector<std::pair<int, int>> cur = {{0, 0}};
            for (int idx : ord) {
                auto [b, s] = cands[idx];
                bool ok = true;
                for (size_t i = 1; i < cur.size(); ++i) {
                    if (!Q.are_non_adj(b, s, cur[i].first, cur[i].second)) { ok = false; break; }
                }
                if (ok) cur.push_back({b, s});
            }
            // Quick 1-for-2 swap on cur
            for (int pass = 0; pass < 4; ++pass) {
                bool imp = false;
                for (size_t ri = 1; ri < cur.size(); ++ri) {
                    // Find candidates conflicting ONLY with cur[ri]
                    std::vector<std::pair<int, int>> free1;
                    for (auto [b, s] : cands) {
                        int cf = 0;
                        for (size_t j = 1; j < cur.size(); ++j) {
                            if (j == ri) continue;
                            if (!Q.are_non_adj(b, s, cur[j].first, cur[j].second)) { cf = 1; break; }
                        }
                        if (cf == 0) free1.push_back({b, s});
                    }
                    if (free1.size() >= 2) {
                        for (size_t u = 0; u < free1.size() && !imp; ++u)
                            for (size_t v = u + 1; v < free1.size(); ++v)
                                if (Q.are_non_adj(free1[u].first, free1[u].second, free1[v].first, free1[v].second)) {
                                    cur[ri] = free1[u];
                                    cur.push_back(free1[v]);
                                    imp = true;
                                    break;
                                }
                    }
                    if (imp) break;
                }
                if (!imp) break;
            }
            if (cur.size() > local_best.size()) local_best = cur;
        }
        #pragma omp critical
        { if (local_best.size() > best_multi.size()) best_multi = local_best; }
    }
    return best_multi;
}

// Fast Deep Search for alpha(Q_pure^{box 2}) (Gate >= 130 => rate 3.25972 > 3.25884075!)
static int search_alpha_Q_square(const MultiSubspaceQ& Q, const std::vector<std::pair<int, int>>& base_I,
                                 int& n_subspaces_used) {
    // Vertices of Q_pure^{box 2} are pairs ((a1, s1), (a2, s2))!
    // Non-adjacent iff are_non_adj(a1,s1,b1,t1) || are_non_adj(a2,s2,b2,t2)!
    struct Pt2 { int a1, s1, a2, s2; };
    auto indep2 = [&](const Pt2& p, const Pt2& q) -> bool {
        return Q.are_non_adj(p.a1, p.s1, q.a1, q.s1) || Q.are_non_adj(p.a2, p.s2, q.a2, q.s2);
    };

    // Precompute non-neighbors of (a, 0) for fast proposal generation
    std::vector<std::vector<std::pair<int, int>>> non_nbs_0(Q.K);
    for (int a = 0; a < Q.K; ++a) {
        for (int b = 0; b < Q.K; ++b)
            for (int s = 0; s < 2401; ++s)
                if (!(a == b && s == 0) && Q.are_non_adj(a, 0, b, s))
                    non_nbs_0[a].push_back({b, s});
    }

    int global_best = 0;
    std::vector<Pt2> global_wit;

    const int N_TRIALS = 24;
    #pragma omp parallel
    {
        std::mt19937_64 rng(999999ULL + 1337 * omp_get_thread_num());
        int local_best = 0;
        std::vector<Pt2> local_wit;

        #pragma omp for schedule(dynamic)
        for (int tr = 0; tr < N_TRIALS; ++tr) {
            std::vector<Pt2> cur;
            cur.reserve(200);

            // Half the trials start from product base_I x base_I (size |base_I|^2 = 81..121),
            // half start from scratch (random greedy)!
            if (tr % 2 == 0) {
                for (auto [a1, s1] : base_I)
                    for (auto [a2, s2] : base_I)
                        cur.push_back({a1, s1, a2, s2});
            }

            // Greedy completion via high-volume random sampling over Q_pure^{box 2}
            auto greedy_add = [&](int n_probes) {
                for (int t = 0; t < n_probes; ++t) {
                    Pt2 cand{
                        (int)(rng() % Q.K), (int)(rng() % 2401),
                        (int)(rng() % Q.K), (int)(rng() % 2401)
                    };
                    bool ok = true;
                    for (const auto& p : cur) {
                        if (!indep2(cand, p)) { ok = false; break; }
                    }
                    if (ok) cur.push_back(cand);
                }
            };

            greedy_add(40000);
            if ((int)cur.size() > local_best) { local_best = (int)cur.size(); local_wit = cur; }

            // Deep Ruin-and-Recreate + 1-for-2 / 2-for-3 ILS (100 rounds!)
            for (int rnd = 0; rnd < 90; ++rnd) {
                if (rnd % 4 == 3 && (int)cur.size() + 3 < local_best) cur = local_wit;

                // Remove k_rem random elements (or 1-element targeted swap!)
                int k_rem = (rnd % 3 == 0) ? 1 : (rnd % 3 == 1 ? 3 : 6);
                std::vector<Pt2> removed;
                for (int r = 0; r < k_rem && !cur.empty(); ++r) {
                    int idx = (int)(rng() % cur.size());
                    removed.push_back(cur[idx]);
                    cur[idx] = cur.back();
                    cur.pop_back();
                }

                // Sample candidates near removed points (sharing one non-adjacent coordinate OR random!)
                int n_try = (k_rem == 1) ? 12000 : 18000;
                for (int t = 0; t < n_try; ++t) {
                    Pt2 cand;
                    if (t % 3 == 0 && !removed.empty()) {
                        // Near a removed vertex: mutate 1 coordinate to force non-adjacency
                        const auto& base = removed[rng() % removed.size()];
                        if (rng() & 1) {
                            cand = {base.a1, (int)(rng() % 2401), (int)(rng() % Q.K), (int)(rng() % 2401)};
                        } else {
                            cand = {(int)(rng() % Q.K), (int)(rng() % 2401), base.a2, (int)(rng() % 2401)};
                        }
                    } else {
                        cand = {(int)(rng() % Q.K), (int)(rng() % 2401), (int)(rng() % Q.K), (int)(rng() % 2401)};
                    }
                    bool ok = true;
                    for (const auto& p : cur) {
                        if (!indep2(cand, p)) { ok = false; break; }
                    }
                    if (ok) cur.push_back(cand);
                }

                if ((int)cur.size() > local_best) {
                    local_best = (int)cur.size();
                    local_wit = cur;
                }
            }
        }
        #pragma omp critical
        {
            if (local_best > global_best) { global_best = local_best; global_wit = local_wit; }
        }
    }

    // Strict independent verification of global_wit in Q_pure^{box 2}!
    bool used[6] = {};
    for (size_t i = 0; i < global_wit.size(); ++i) {
        used[global_wit[i].a1] = true;
        used[global_wit[i].a2] = true;
        for (size_t j = i + 1; j < global_wit.size(); ++j) {
            if (!indep2(global_wit[i], global_wit[j])) {
                std::fprintf(stderr, "FATAL: Q_pure^2 witness verification failed!\n");
                std::exit(1);
            }
        }
    }
    n_subspaces_used = 0;
    for (int a = 0; a < Q.K; ++a) if (used[a]) n_subspaces_used++;
    return global_best;
}

int main() {
    std::printf("=== Stage 26 Fused Cycle 6 — Probe P1b: Frobenius-Coupled [7,3]_7 Q_pure & Q_pure^2 Search ===\n");
    std::printf("Break-Gates: alpha(Q_pure) >= 12 (3.2836) OR alpha(Q_pure^2) >= 130 (3.25972 > 3.258840750759)\n");
    std::fflush(stdout);

    const char* path = "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_p1b_fams.txt";
    FILE* fp = std::fopen(path, "r");
    if (!fp) { std::fprintf(stderr, "Missing %s\n", path); return 1; }
    int n_fams = 0;
    if (std::fscanf(fp, "%d", &n_fams) != 1) return 1;

    for (int fi = 0; fi < n_fams; ++fi) {
        MultiSubspaceQ Q{};
        char buf[128];
        if (std::fscanf(fp, "%127s %d", buf, &Q.K) != 2) break;
        Q.name = buf;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 7; ++j) std::fscanf(fp, "%d", &Q.C0[i][j]);
        for (int a = 0; a < Q.K; ++a)
            for (int j = 0; j < 7; ++j) std::fscanf(fp, "%d", &Q.exts[a][j]);

        build_multi_q(Q);
        int tot_cross = 0;
        for (int a = 0; a < Q.K; ++a)
            for (int b = a + 1; b < Q.K; ++b) tot_cross += Q.n0_ab[a][b];

        int single_a = 0;
        auto base_I = search_alpha_Q(Q, single_a);
        int multi_a = (int)base_I.size();
        bool used1[6] = {};
        for (auto [a, s] : base_I) used1[a] = true;
        int nsub1 = 0;
        for (int a = 0; a < Q.K; ++a) if (used1[a]) nsub1++;

        int nsub2 = 0;
        int sq_a = search_alpha_Q_square(Q, base_I, nsub2);
        double rate1 = std::pow((double)multi_a * 343.0, 1.0 / 7.0);
        double rate2 = std::pow((double)sq_a * 343.0 * 343.0, 1.0 / 14.0);

        std::printf("  %-34s | K=%d, N0(U0)=%4d, sum_cross=%3d | single_a=%2d, multi_a=%2d (subs=%d, rate=%.5f) | "
                    "Q^2_alpha=%3d (subs=%d, rate=%.5f, Gate=130)\n",
                    Q.name.c_str(), Q.K, Q.n0_aa[0], tot_cross, single_a, multi_a, nsub1, rate1,
                    sq_a, nsub2, rate2);
        std::fflush(stdout);
    }
    std::fclose(fp);
    return 0;
}
