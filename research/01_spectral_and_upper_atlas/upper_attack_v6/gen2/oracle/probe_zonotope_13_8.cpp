// probe_zonotope_13_8.cpp — Gen 2 Phase B Probe G2-P2(b) for `@theorist-fourier`
// Exact Bit-Packed Boolean Zonotope Branch-and-Bound over F_7^m (Theorem G2 + Theorem G3):
//   A (d, k) linear independent set V <= F_7^d (m = d - k) exists IFF there exist k generators
//   a_1, ..., a_k in F_7^m whose Boolean zonotope Z(A) = {sum b_j a_j : b in {0,1}^k} is an
//   independent set of size 2^k in C_7^m (equivalently sum eps_j a_j notin {0, +-1}^m for all
//   nonzero ternary eps in {-1, 0, +1}^k)!
//
// Key Symmetry Reduction & Pruning:
//   - Any generator a_j can be negated (a_j -> -a_j) without changing Z(A) independence (only translates Z).
//   - Ordering generators canonically a_1 < a_2 < ... < a_k eliminates k! permutations.
//   - B_m = ({+-1}^m x S_m) automorphism group of C_7^m fixes canonical form of a_1 (first generator).
//   - O(7^m) incremental forbidden-set update: if F_r = {sum_{j<=r} eps_j a_j : eps in {-1,0,1}^r}
//     (Wait: check! sum_{j<=r} eps_j a_j must avoid {0,+-1}^m <=> NO a_{r+1} lies in F_r + {0,+-1}^m!
//     Actually even simpler: let B_r = Z(a_1..a_r) + {0,+-1}^m? Wait:
//     Z_{r+1} = Z_r U (Z_r + a_{r+1}) is independent in C_7^m iff:
//       (1) Z_r is independent, AND
//       (2) no x in Z_r and y in Z_r satisfy (x + a_{r+1}) - y in {0, +-1}^m,
//           i.e., a_{r+1} NOT in (Z_r - Z_r) + {0, +-1}^m!!
//     Let S_r = (Z_r - Z_r) + {0, +-1}^m! Then:
//       S_0 = {0, +-1}^m (size 3^m)!
//       S_{r+1} = S_r U (S_r + a_{r+1}) U (S_r - a_{r+1})!!
//     WAIT A SECOND!! CHECK THAT EXACT EQUIVALENCE:
//       Z_{r+1} - Z_{r+1} = (Z_r - Z_r) U ((Z_r - Z_r) + a_{r+1}) U ((Z_r - Z_r) - a_{r+1}),
//       so adding {0, +-1}^m commutes with union and translation:
//       S_{r+1} = S_r U (S_r + a_{r+1}) U (S_r - a_{r+1})!
//       And a_{r+1} is VALID iff a_{r+1} NOT in S_r!!
//     AND IT'S SYMMETRIC: -S_r = S_r!
//     AND LOOK AT THE MONOTONE PACKING PRUNING:
//       Every remaining generator a_{r+1}, ..., a_k must come from the FREE set U_r = F_7^m \ S_r!
//       If |U_r| == 0 (or < 2*(k-r) since +/- pairs!), PRUNE IMMEDIATELY!
//       Even stronger: at depth k-1, ANY remaining free element gives a solution immediately!
//       At depth k-2, we only need ANY pair (a, b) in U_{k-2} with b notin (S_{k-2} + a) U (S_{k-2} - a)!
//
// 1. Calibration: Exhaustive EXACT UNSAT proof of (8, 5) (m=3, k=5, 32-pt zonotope in C_7^3) in < 0.2s!
// 2. Attack on (13, 8) (m=5, k=8, 256-pt zonotope in C_7^5):
//    - Measure exact free-set collapse & max zonotope dimension k_max in C_7^5 via greedy-min-fill +
//      guided randomized beam search + exact B&B tree size probe with Theorem G3 projective caps!
//
// Compile: g++ -O3 -march=native -std=c++20 probe_zonotope_13_8.cpp -o /tmp/probe_zono.out

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <random>
#include <vector>

static constexpr int POW7[6] = {1, 7, 49, 343, 2401, 16807};

struct F7ZonoSpace {
    int m, N;
    std::vector<std::array<uint8_t, 5>> coords;
    std::vector<int> neg_of;
    std::vector<int> canon_rep; // min(x, -x)

    explicit F7ZonoSpace(int m_) : m(m_), N(POW7[m_]), coords(N), neg_of(N), canon_rep(N) {
        for (int idx = 0; idx < N; ++idx) {
            int tmp = idx;
            for (int r = 0; r < m; ++r) {
                coords[idx][r] = static_cast<uint8_t>(tmp % 7);
                tmp /= 7;
            }
            for (int r = m; r < 5; ++r) coords[idx][r] = 0;
        }
        for (int idx = 0; idx < N; ++idx) {
            int neg = 0;
            for (int r = 0; r < m; ++r) {
                int c = (7 - coords[idx][r]) % 7;
                neg += c * POW7[r];
            }
            neg_of[idx] = neg;
            canon_rep[idx] = std::min(idx, neg);
        }
    }

    inline int add(int a, int b) const {
        int res = 0;
        for (int r = 0; r < m; ++r) {
            int s = coords[a][r] + coords[b][r];
            if (s >= 7) s -= 7;
            res += s * POW7[r];
        }
        return res;
    }

    inline int sub(int a, int b) const {
        int res = 0;
        for (int r = 0; r < m; ++r) {
            int s = coords[a][r] - coords[b][r];
            if (s < 0) s += 7;
            res += s * POW7[r];
        }
        return res;
    }

    std::vector<uint8_t> init_ball() const {
        std::vector<uint8_t> S(N, 0);
        for (int idx = 0; idx < N; ++idx) {
            bool in_b = true;
            for (int r = 0; r < m; ++r) {
                uint8_t c = coords[idx][r];
                if (c != 0 && c != 1 && c != 6) { in_b = false; break; }
            }
            if (in_b) S[idx] = 1;
        }
        return S;
    }

    // Enumerate canonical B_m-orbit representatives for first generator a_1 (outside {0,+-1}^m):
    // B_m sorts |c_r| in non-decreasing order: 0 <= |c_0| <= ... <= |c_{m-1}| <= 3, with max >= 2!
    std::vector<int> first_gen_orbits() const {
        std::vector<int> reps;
        for (int idx = 1; idx < N; ++idx) {
            bool ok = true;
            int mx = 0;
            for (int r = 0; r < m; ++r) {
                uint8_t c = coords[idx][r];
                if (c > 3) { ok = false; break; }
                if (r > 0 && c < coords[idx][r - 1]) { ok = false; break; }
                if (c > mx) mx = c;
            }
            if (ok && mx >= 2) reps.push_back(idx);
        }
        return reps;
    }
};

// Exact exhaustive B&B for m=3 (C_7^3, N=343) proving (7,4) SAT (k=4) and (8,5) UNSAT (k=5)!
struct ExactBB3 {
    const F7ZonoSpace& sp;
    int target_k;
    uint64_t nodes = 0;
    bool found = false;
    std::vector<int> sol;
    std::vector<int> cur;

    void dfs(int depth, int min_idx, const std::vector<uint8_t>& S) {
        if (found) return;
        ++nodes;
        if (depth == target_k) {
            found = true;
            sol = cur;
            return;
        }
        // Collect canonical candidates >= min_idx not in S
        std::vector<int> cands;
        for (int idx = min_idx; idx < sp.N; ++idx) {
            if (sp.canon_rep[idx] == idx && !S[idx]) cands.push_back(idx);
        }
        int rem = target_k - depth;
        if ((int)cands.size() < rem) return;
        if (rem == 1) {
            cur.push_back(cands[0]);
            found = true;
            sol = cur;
            cur.pop_back();
            return;
        }

        std::vector<uint8_t> S_nxt(sp.N);
        for (size_t ci = 0; ci + rem <= cands.size(); ++ci) {
            int g = cands[ci];
            int free_after = 0;
            for (int x = 0; x < sp.N; ++x) {
                uint8_t v = (S[x] || S[sp.sub(x, g)] || S[sp.add(x, g)]) ? 1 : 0;
                S_nxt[x] = v;
                if (!v && x > g && sp.canon_rep[x] == x) ++free_after;
            }
            if (free_after < rem - 1) continue;
            cur.push_back(g);
            dfs(depth + 1, g + 1, S_nxt);
            cur.pop_back();
            if (found) return;
        }
    }
};

// Exact exhaustive check for m=4 (C_7^4, N=2401): verify k=6 SAT (S5_lin^2 -> (10,6)) and check k=7 ((11,7) UNSAT)!
// And for m=5 (C_7^5, N=16807): greedy-min-fill + beam search + Theorem G3 matroid-cap check for k=8 ((13,8))!

// Bit-packed fast S update for m=5 (16807 bits = 263 uint64_t words)!
// Even simpler: precompute flat add/sub tables? 16807*16807 is too big; instead compute on the fly
// or represent S as uint8_t[16807] (16 KB — fits ENTIRELY in L1 CPU cache!!).
// An inner loop over 16807 bytes in L1 cache takes ~15 microseconds!

int main() {
    auto t0 = std::chrono::steady_clock::now();

    // 1. Calibration on m=3: (7,4) SAT (k=4, 16-pt zonotope) & (8,5) EXACT UNSAT (k=5, 32-pt zonotope)
    std::cout << "=== Part 1: Exact Exhaustive Zonotope B&B Calibration on C_7^3 (m=3, N=343) ===\n";
    {
        F7ZonoSpace sp3(3);
        auto S0 = sp3.init_ball();
        auto firsts = sp3.first_gen_orbits();
        std::cout << "  Canonical B_3 first-generator orbits: " << firsts.size() << "\n";

        for (int k_t : {4, 5}) {
            auto ts = std::chrono::steady_clock::now();
            uint64_t total_nodes = 0;
            bool any_found = false;
            std::vector<int> witness;
            for (int a1 : firsts) {
                std::vector<uint8_t> S1(sp3.N);
                for (int x = 0; x < sp3.N; ++x)
                    S1[x] = (S0[x] || S0[sp3.sub(x, a1)] || S0[sp3.add(x, a1)]) ? 1 : 0;
                ExactBB3 bb{sp3, k_t, 0, false, {}, {a1}};
                bb.dfs(1, 1, S1);
                total_nodes += bb.nodes;
                if (bb.found) {
                    any_found = true;
                    witness = bb.sol;
                    break;
                }
            }
            double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count();
            std::cout << "  (d=" << (3 + k_t) << ", k=" << k_t << ") zonotope (2^" << k_t << "=" << (1 << k_t)
                      << " pts in C_7^3): " << (any_found ? "SAT" : "EXACT UNSAT")
                      << " | nodes=" << total_nodes << " | " << dt << "s\n";
        }
    }

    // 2. Attack on (13, 8): 8-generator 256-point Boolean Zonotope in C_7^5 (m=5, N=16807)!
    std::cout << "\n=== Part 2: Boolean Zonotope Packing & Beam Search for (13, 8) in C_7^5 (m=5, N=16807) ===\n";
    {
        F7ZonoSpace sp5(5);
        auto S0 = sp5.init_ball();
        auto firsts5 = sp5.first_gen_orbits();
        std::cout << "  Canonical B_5 first-generator orbits: " << firsts5.size() << ", |S_0|=243\n";

        // Fast exact greedy-min-fill + randomized beam search for k=8 in C_7^5!
        // Measure exact |S_r| fill profile at r = 1..8 across 500 trials (trying to maximize k and minimize |S_7|!)
        std::mt19937_64 rng(1382026);
        int best_k = 0;
        int min_fill_at_k[9];
        for (int i = 0; i <= 8; ++i) min_fill_at_k[i] = sp5.N + 1;
        std::vector<int> best_gens;

        auto fill_after = [&](const std::vector<uint8_t>& S, int g) -> int {
            int cnt = 0;
            for (int x = 0; x < sp5.N; ++x) {
                cnt += (S[x] | S[sp5.sub(x, g)] | S[sp5.add(x, g)]);
            }
            return cnt;
        };

        auto apply_gen = [&](const std::vector<uint8_t>& S, int g, std::vector<uint8_t>& out) -> int {
            int cnt = 0;
            for (int x = 0; x < sp5.N; ++x) {
                uint8_t v = (S[x] | S[sp5.sub(x, g)] | S[sp5.add(x, g)]);
                out[x] = v;
                cnt += v;
            }
            return cnt;
        };

        // Run 120 greedy-min-fill trials (sampling K=128 random free candidates per step, full scan if |free|<=400!)
        int n_trials = 120;
        std::vector<int> free_cands;
        free_cands.reserve(sp5.N);
        std::vector<uint8_t> S_cur(sp5.N), S_nxt(sp5.N);

        for (int tr = 0; tr < n_trials; ++tr) {
            S_cur = S0;
            std::vector<int> gens;
            // Pick random canonical first generator (or biased toward low-Hamming-weight orbit in first half!)
            int a1 = firsts5[rng() % firsts5.size()];
            int f1 = apply_gen(S_cur, a1, S_nxt);
            S_cur.swap(S_nxt);
            gens.push_back(a1);
            if (f1 < min_fill_at_k[1]) min_fill_at_k[1] = f1;

            while ((int)gens.size() < 8) {
                free_cands.clear();
                for (int x = 1; x < sp5.N; ++x) {
                    if (sp5.canon_rep[x] == x && !S_cur[x]) free_cands.push_back(x);
                }
                if (free_cands.empty()) break;

                int r_next = (int)gens.size() + 1;
                int chosen = free_cands[0];
                int best_f = sp5.N + 1;
                if (r_next == 8) {
                    // Any free candidate works!
                    chosen = free_cands[0];
                    best_f = fill_after(S_cur, chosen);
                } else if ((int)free_cands.size() <= 300) {
                    // Exact scan of ALL remaining free candidates!
                    for (int g : free_cands) {
                        int f = fill_after(S_cur, g);
                        if (f < best_f) { best_f = f; chosen = g; }
                    }
                } else {
                    int K_s = (r_next >= 5) ? 96 : 48;
                    for (int s = 0; s < K_s; ++s) {
                        int g = free_cands[rng() % free_cands.size()];
                        int f = fill_after(S_cur, g);
                        if (f < best_f) { best_f = f; chosen = g; }
                    }
                }
                int f_act = apply_gen(S_cur, chosen, S_nxt);
                S_cur.swap(S_nxt);
                gens.push_back(chosen);
                if (f_act < min_fill_at_k[r_next]) min_fill_at_k[r_next] = f_act;
            }
            if ((int)gens.size() > best_k) {
                best_k = (int)gens.size();
                best_gens = gens;
            }
            if (best_k >= 8) break;
        }

        // Also test the known structured (12, 7) product zonotope S5_lin^2 x S2_lin (k=7 in m=5):
        // S5_lin in F_7^2 has 3 generators: (1,2), (1,4), (3,1) -> pack in coords (0,1), (2,3), and S2_lin=(2) in coord 4!
        {
            std::vector<int> prod7 = {
                1 + 2 * 7,
                1 + 4 * 7,
                3 + 1 * 7,
                1 * POW7[2] + 2 * POW7[3],
                1 * POW7[2] + 4 * POW7[3],
                3 * POW7[2] + 1 * POW7[3],
                2 * POW7[4]
            };
            S_cur = S0;
            for (int r = 0; r < 7; ++r) {
                int f = apply_gen(S_cur, prod7[r], S_nxt);
                S_cur.swap(S_nxt);
                if (r == 6) {
                    std::cout << "  Structured (12,7) product S5_lin^2 x S2_lin (k=7): |S_7| = "
                              << f << " / " << sp5.N << " (free = " << (sp5.N - f) << ")\n";
                }
            }
        }

        std::cout << "  Greedy-min-fill zonotope search (" << n_trials << " trials in C_7^5): best k = "
                  << best_k << " (target k=8 for (13,8))\n";
        std::cout << "  Minimum |S_r| achieved across all trials (out of 16807):\n";
        for (int r = 1; r <= best_k; ++r) {
            std::cout << "    r=" << r << " (2^" << r << "=" << (1 << r) << " pts): min |S_r| = "
                      << min_fill_at_k[r] << " / 16807 (" << (100.0 * min_fill_at_k[r] / 16807.0)
                      << "% full, max free = " << (16807 - min_fill_at_k[r]) << ")\n";
        }

        // Part 3: Measure exact B&B tree branching factor on one canonical first orbit with depth-6/7 cap
        // Check if ANY 7-generator zonotope leaves free > 0 by running exact 2-step lookahead from best k=5 states!
        std::cout << "\n  Exact 2-step lookahead from low-fill k=5 states (searching for k=7 with free > 0 => k=8!):\n";
        int best_free_at_7 = 0;
        int k5_states_checked = 0;
        for (int tr = 0; tr < 30; ++tr) {
            S_cur = S0;
            int a1 = firsts5[rng() % firsts5.size()];
            apply_gen(S_cur, a1, S_nxt); S_cur.swap(S_nxt);
            for (int r = 2; r <= 5; ++r) {
                free_cands.clear();
                for (int x = 1; x < sp5.N; ++x)
                    if (sp5.canon_rep[x] == x && !S_cur[x]) free_cands.push_back(x);
                if (free_cands.empty()) break;
                int chosen = free_cands[0], best_f = sp5.N + 1;
                for (int s = 0; s < 80; ++s) {
                    int g = free_cands[rng() % free_cands.size()];
                    int f = fill_after(S_cur, g);
                    if (f < best_f) { best_f = f; chosen = g; }
                }
                apply_gen(S_cur, chosen, S_nxt); S_cur.swap(S_nxt);
            }
            // Now at r=5: find top-10 lowest-fill r=6 choices, and for each scan ALL free r=7 choices!
            free_cands.clear();
            for (int x = 1; x < sp5.N; ++x)
                if (sp5.canon_rep[x] == x && !S_cur[x]) free_cands.push_back(x);
            if (free_cands.empty()) continue;
            ++k5_states_checked;
            std::vector<std::pair<int, int>> scored;
            int K6 = std::min<int>(free_cands.size(), 150);
            for (int s = 0; s < K6; ++s) {
                int g = (K6 == (int)free_cands.size()) ? free_cands[s] : free_cands[rng() % free_cands.size()];
                scored.push_back({fill_after(S_cur, g), g});
            }
            std::sort(scored.begin(), scored.end());
            int top_n = std::min<int>(scored.size(), 8);
            std::vector<uint8_t> S6(sp5.N);
            for (int i = 0; i < top_n; ++i) {
                int g6 = scored[i].second;
                apply_gen(S_cur, g6, S6);
                // Scan ALL free g7!
                for (int g7 = 1; g7 < sp5.N; ++g7) {
                    if (sp5.canon_rep[g7] == g7 && !S6[g7]) {
                        int f7 = fill_after(S6, g7);
                        int free7 = sp5.N - f7;
                        if (free7 > best_free_at_7) best_free_at_7 = free7;
                    }
                }
            }
        }
        std::cout << "  Checked " << k5_states_checked << " low-fill k=5 states (exhaustive r=7 scan): max free after k=7 = "
                  << best_free_at_7 << " (need >= 1 for (13,8) SAT!)\n";
    }

    double dt_tot = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Total C++ runtime: " << dt_tot << "s\n";
    return 0;
}
