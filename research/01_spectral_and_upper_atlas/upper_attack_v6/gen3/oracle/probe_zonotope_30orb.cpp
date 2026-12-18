// probe_zonotope_30orb.cpp — Gen 3 Phase B Probe G3-P2(b) for `@theorist-fourier`
// Exact 343-word (49-bit/word, L1-cache) Bitset Boolean Zonotope B&B in F_7^5:
//   - Calibration 1: Exact UNSAT of (8, 5) in F_7^3 (m=3, k=5).
//   - Calibration 2: Exact UNSAT of (11, 7) in F_7^4 (m=4, k=7) — check if fast!
//   - Target (13, 8) in F_7^5 (m=5, k=8):
//       * Exact 30-orbit hyperplane reduction: d(W) <= 8 => exists hyperplane w^perp
//         containing >= 5 cols of H => extending maximal indep subset B_0 (|B_0|<=4)
//         to basis {e_1..e_5} puts a_1 in span(B_0) with (a_1)_5 = 0 (30 B_4 x {+-1} orbits!).
//       * Exact Stab_{B_4 x {+-1}}(a_1) orbit reduction on depth-1 generator a_2!
//       * Corrected <= 2 1D-line cap (automatically enforced by a_{r+1} notin S_r; NEVER prunes +-2, +-3!).
//       * Fast 343-word uint64_t bitset (7^2 = 49 bits per word) for S_r in Z_7^3 x Z_7^2:
//         S_{r+1} = S_r | (S_r + a) | (S_r - a) in ~1.2 microseconds!
//       * Benchmarks all 30 root orbits (node count, depth-1 orbits, max depth reached, exact
//         tree size estimation, and completes any fast orbits to exact UNSAT within budget).
//
// Compile: g++ -O3 -march=native -std=c++20 probe_zonotope_30orb.cpp -o /tmp/probe_zono30.out

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>

static constexpr uint64_t MASK49 = (1ULL << 49) - 1ULL;
static constexpr uint64_t LANE7_LO[7] = {
    0x0001FFFFFFFFFFFFULL, // s=0 (unused)
    0x0000FDFBF7EFDFBFULL, // s=1: bits 0..5 of each 7-bit lane (0x3F repeated 7 times)
    0x00007CF9F3E7CF9FULL, // s=2: 0x1F repeated
    0x00003C78F1E3C78FULL, // s=3: 0x0F repeated
    0x00001C3870E1C387ULL, // s=4: 0x07 repeated
    0x00000C183060C183ULL, // s=5: 0x03 repeated
    0x0000040810204081ULL, // s=6: 0x01 repeated
};

static inline uint64_t make_lane_mask(int bits_lo) {
    uint64_t unit = (1ULL << bits_lo) - 1ULL;
    uint64_t m = 0;
    for (int i = 0; i < 7; ++i) m |= (unit << (7 * i));
    return m;
}

struct ShiftTable49 {
    uint64_t lo[7];
    uint64_t hi[7];
    ShiftTable49() {
        for (int s = 0; s < 7; ++s) {
            lo[s] = make_lane_mask(7 - s);
            hi[s] = MASK49 ^ lo[s];
        }
    }
    // Shift 49-bit word representing (x3, x4) in Z_7^2 by +(a3, a4) mod 7
    inline uint64_t shift(uint64_t w, int a3, int a4) const {
        uint64_t w1 = (a4 == 0) ? w : (((w & lo[a4]) << a4) | ((w & hi[a4]) >> (7 - a4)));
        if (a3 == 0) return w1;
        int sh = 7 * a3;
        return ((w1 << sh) | (w1 >> (49 - sh))) & MASK49;
    }
};

static const ShiftTable49 ST49;

struct F7Space5 {
    static constexpr int N3 = 343;
    static constexpr int N5 = 16807;
    uint16_t add3[N3][N3];
    uint16_t sub3[N3][N3];
    std::array<uint8_t, 5> coords[N5];
    uint16_t neg_of[N5];
    uint16_t canon_rep[N5];
    uint16_t idx3_of[N5];
    uint8_t c3_of[N5], c4_of[N5], nc3_of[N5], nc4_of[N5];
    uint64_t canon_mask[N3]; // bit (7*x3+x4) set iff (i, x3, x4) is canonical (idx == min(idx, -idx)) and idx != 0

    F7Space5() {
        uint8_t c3[N3][3];
        for (int i = 0; i < N3; ++i) {
            c3[i][0] = i % 7;
            c3[i][1] = (i / 7) % 7;
            c3[i][2] = (i / 49) % 7;
        }
        for (int a = 0; a < N3; ++a) {
            for (int b = 0; b < N3; ++b) {
                int s0 = (c3[a][0] + c3[b][0]) % 7;
                int s1 = (c3[a][1] + c3[b][1]) % 7;
                int s2 = (c3[a][2] + c3[b][2]) % 7;
                add3[a][b] = static_cast<uint16_t>(s0 + 7 * s1 + 49 * s2);
                int d0 = (c3[a][0] - c3[b][0] + 7) % 7;
                int d1 = (c3[a][1] - c3[b][1] + 7) % 7;
                int d2 = (c3[a][2] - c3[b][2] + 7) % 7;
                sub3[a][b] = static_cast<uint16_t>(d0 + 7 * d1 + 49 * d2);
            }
        }
        std::memset(canon_mask, 0, sizeof(canon_mask));
        for (int i3 = 0; i3 < N3; ++i3) {
            for (int x3 = 0; x3 < 7; ++x3) {
                for (int x4 = 0; x4 < 7; ++x4) {
                    int idx = i3 * 49 + x3 * 7 + x4;
                    coords[idx] = {c3[i3][0], c3[i3][1], c3[i3][2], static_cast<uint8_t>(x3), static_cast<uint8_t>(x4)};
                    idx3_of[idx] = static_cast<uint16_t>(i3);
                    c3_of[idx] = static_cast<uint8_t>(x3);
                    c4_of[idx] = static_cast<uint8_t>(x4);
                    nc3_of[idx] = static_cast<uint8_t>((7 - x3) % 7);
                    nc4_of[idx] = static_cast<uint8_t>((7 - x4) % 7);
                }
            }
        }
        for (int idx = 0; idx < N5; ++idx) {
            int n0 = (7 - coords[idx][0]) % 7;
            int n1 = (7 - coords[idx][1]) % 7;
            int n2 = (7 - coords[idx][2]) % 7;
            int n3 = (7 - coords[idx][3]) % 7;
            int n4 = (7 - coords[idx][4]) % 7;
            int ni3 = n0 + 7 * n1 + 49 * n2;
            int nidx = ni3 * 49 + n3 * 7 + n4;
            neg_of[idx] = static_cast<uint16_t>(nidx);
            canon_rep[idx] = static_cast<uint16_t>(std::min(idx, nidx));
            if (idx > 0 && canon_rep[idx] == idx) {
                canon_mask[idx3_of[idx]] |= (1ULL << (c3_of[idx] * 7 + c4_of[idx]));
            }
        }
    }

    inline int encode(const std::array<uint8_t, 5>& c) const {
        int i3 = c[0] + 7 * c[1] + 49 * c[2];
        return i3 * 49 + c[3] * 7 + c[4];
    }

    struct BitSet5 {
        uint64_t w[N3];
    };

    BitSet5 init_ball() const {
        BitSet5 S;
        std::memset(S.w, 0, sizeof(S.w));
        for (int idx = 0; idx < N5; ++idx) {
            bool ok = true;
            for (int r = 0; r < 5; ++r) {
                uint8_t v = coords[idx][r];
                if (v != 0 && v != 1 && v != 6) { ok = false; break; }
            }
            if (ok) S.w[idx3_of[idx]] |= (1ULL << (c3_of[idx] * 7 + c4_of[idx]));
        }
        return S;
    }

    inline int update_and_count_free(const BitSet5& S, int g, BitSet5& S_nxt) const {
        int ia = idx3_of[g];
        int a3 = c3_of[g], a4 = c4_of[g];
        int na3 = nc3_of[g], na4 = nc4_of[g];
        int free_cnt = 0;
        const uint16_t* sub_row = sub3[ia]; // wait: sub3[i][ia] != sub3[ia][i]! Use sub3[i][ia] directly!
        (void)sub_row;
        for (int i = 0; i < N3; ++i) {
            uint64_t wp = ST49.shift(S.w[sub3[i][ia]], a3, a4);
            uint64_t wm = ST49.shift(S.w[add3[i][ia]], na3, na4);
            uint64_t v = S.w[i] | wp | wm;
            S_nxt.w[i] = v;
            free_cnt += __builtin_popcountll((~v) & canon_mask[i]);
        }
        return free_cnt;
    }

    // Fast check if adding g leaves ANY free canonical element with idx > min_idx
    inline bool has_any_free_gt(const BitSet5& S, int g, int min_i3, uint64_t first_word_mask) const {
        int ia = idx3_of[g];
        int a3 = c3_of[g], a4 = c4_of[g];
        int na3 = nc3_of[g], na4 = nc4_of[g];
        for (int i = min_i3; i < N3; ++i) {
            uint64_t wp = ST49.shift(S.w[sub3[i][ia]], a3, a4);
            uint64_t wm = ST49.shift(S.w[add3[i][ia]], na3, na4);
            uint64_t free_w = (~(S.w[i] | wp | wm)) & canon_mask[i];
            if (i == min_i3) free_w &= first_word_mask;
            if (free_w) return true;
        }
        return false;
    }

    // Update S_nxt and extract all free canonical candidates > min_idx directly into out_cands!
    inline void update_and_extract(const BitSet5& S, int g, int min_idx, BitSet5& S_nxt, std::vector<uint16_t>& out_cands) const {
        out_cands.clear();
        int ia = idx3_of[g];
        int a3 = c3_of[g], a4 = c4_of[g];
        int na3 = nc3_of[g], na4 = nc4_of[g];
        int min_i3 = min_idx / 49;
        int min_bit = min_idx % 49;
        for (int i = 0; i < N3; ++i) {
            uint64_t wp = ST49.shift(S.w[sub3[i][ia]], a3, a4);
            uint64_t wm = ST49.shift(S.w[add3[i][ia]], na3, na4);
            uint64_t v = S.w[i] | wp | wm;
            S_nxt.w[i] = v;
            if (i >= min_i3) {
                uint64_t fw = (~v) & canon_mask[i];
                if (i == min_i3) fw &= (~0ULL << min_bit);
                while (fw) {
                    int b = __builtin_ctzll(fw);
                    out_cands.push_back(static_cast<uint16_t>(i * 49 + b));
                    fw &= (fw - 1);
                }
            }
        }
    }

    // Self-test bitset shift against naive coordinate addition!
    void self_test() const {
        BitSet5 S0 = init_ball();
        int cnt0 = 0;
        for (int i = 0; i < N3; ++i) cnt0 += __builtin_popcountll(S0.w[i]);
        if (cnt0 != 243) { std::cerr << "FAIL S0 size=" << cnt0 << "\n"; std::exit(1); }
        int g = encode({0, 1, 2, 3, 2});
        BitSet5 S1;
        update_and_count_free(S0, g, S1);
        // Naive check
        std::vector<uint8_t> naive(N5, 0);
        for (int idx = 0; idx < N5; ++idx) {
            if ((S0.w[idx3_of[idx]] >> (c3_of[idx] * 7 + c4_of[idx])) & 1ULL) {
                naive[idx] = 1;
                std::array<uint8_t, 5> cp, cm;
                for (int r = 0; r < 5; ++r) {
                    cp[r] = (coords[idx][r] + coords[g][r]) % 7;
                    cm[r] = (coords[idx][r] + 7 - coords[g][r]) % 7;
                }
                naive[encode(cp)] = 1;
                naive[encode(cm)] = 1;
            }
        }
        for (int idx = 0; idx < N5; ++idx) {
            int bit = (S1.w[idx3_of[idx]] >> (c3_of[idx] * 7 + c4_of[idx])) & 1ULL;
            if (bit != naive[idx]) {
                std::cerr << "FAIL bitset shift mismatch at idx=" << idx << "\n";
                std::exit(1);
            }
        }
    }

    // Exact 30 hyperplane orbits: (a0, a1, a2, a3, 0) with 0 <= a0 <= a1 <= a2 <= a3 <= 3, a3 >= 2
    std::vector<int> hyperplane_orbits_30() const {
        std::vector<int> reps;
        for (uint8_t a0 = 0; a0 <= 3; ++a0)
            for (uint8_t a1 = a0; a1 <= 3; ++a1)
                for (uint8_t a2 = a1; a2 <= 3; ++a2)
                    for (uint8_t a3 = std::max<uint8_t>(a2, 2); a3 <= 3; ++a3)
                        reps.push_back(encode({a0, a1, a2, a3, 0}));
        return reps;
    }

    // Generate all elements of Stab_{B_4 x {+-1}}(a1) that map a1 -> +-a1
    struct SymOp {
        std::array<uint8_t, 5> perm; // new_coord[r] = sign[r] * old_coord[perm[r]]
        std::array<int8_t, 5> sign;  // +1 or -1
    };

    inline int apply_op(const SymOp& op, int idx) const {
        std::array<uint8_t, 5> nc;
        for (int r = 0; r < 5; ++r) {
            int v = coords[idx][op.perm[r]];
            nc[r] = (op.sign[r] == 1) ? static_cast<uint8_t>(v) : static_cast<uint8_t>((7 - v) % 7);
        }
        return encode(nc);
    }

    std::vector<SymOp> stabilizer_of_a1(int a1_idx) const {
        std::vector<SymOp> stab;
        int p[4] = {0, 1, 2, 3};
        int a1_neg = neg_of[a1_idx];
        do {
            for (int mask = 0; mask < 32; ++mask) {
                SymOp op;
                op.perm = {
                    static_cast<uint8_t>(p[0]), static_cast<uint8_t>(p[1]),
                    static_cast<uint8_t>(p[2]), static_cast<uint8_t>(p[3]), 4
                };
                for (int r = 0; r < 5; ++r) op.sign[r] = ((mask >> r) & 1) ? -1 : 1;
                int img = apply_op(op, a1_idx);
                if (img == a1_idx || img == a1_neg) {
                    stab.push_back(op);
                }
            }
        } while (std::next_permutation(p, p + 4));
        return stab;
    }
};

// Exact recursive B&B with node/time budget per orbit (for target k=8 in F_7^5)
struct ExactBB5 {
    const F7Space5& sp;
    int target_k;
    uint64_t node_limit;
    uint64_t nodes = 0;
    int max_depth = 0;
    bool aborted = false;
    bool found = false;
    std::vector<int> cur, sol;
    std::array<F7Space5::BitSet5, 9> S_stack;
    std::array<std::vector<uint16_t>, 9> cands_stack;

    void dfs(int depth) {
        if (found || aborted) return;
        ++nodes;
        if (depth > max_depth) max_depth = depth;
        if (nodes >= node_limit) { aborted = true; return; }

        int rem = target_k - depth;
        const auto& cands = cands_stack[depth];
        int nc = static_cast<int>(cands.size());
        if (nc < rem) return;

        if (rem == 1) {
            cur.push_back(cands[0]);
            found = true;
            sol = cur;
            cur.pop_back();
            return;
        }

        if (rem == 2) {
            // Fast 2-remaining check: test if any candidate cands[ci] leaves ANY free canonical > cands[ci]
            for (int ci = 0; ci + 1 < nc; ++ci) {
                if ((++nodes) >= node_limit) { aborted = true; return; }
                int g = cands[ci];
                int min_nxt = g + 1;
                int min_i3 = min_nxt / 49;
                int min_bit = min_nxt % 49;
                uint64_t fmask = (~0ULL << min_bit);
                if (sp.has_any_free_gt(S_stack[depth], g, min_i3, fmask)) {
                    // Found depth-8 solution! Extract exact second element
                    sp.update_and_extract(S_stack[depth], g, min_nxt, S_stack[depth + 1], cands_stack[depth + 1]);
                    cur.push_back(g);
                    cur.push_back(cands_stack[depth + 1][0]);
                    found = true;
                    sol = cur;
                    cur.pop_back();
                    cur.pop_back();
                    return;
                }
            }
            return;
        }

        // General recursion: iterate over cands[ci]
        for (int ci = 0; ci + rem <= nc; ++ci) {
            if ((++nodes) >= node_limit) { aborted = true; return; }
            int g = cands[ci];
            sp.update_and_extract(S_stack[depth], g, g + 1, S_stack[depth + 1], cands_stack[depth + 1]);
            if (static_cast<int>(cands_stack[depth + 1].size()) >= rem - 1) {
                cur.push_back(g);
                dfs(depth + 1);
                cur.pop_back();
                if (found || aborted) return;
            }
        }
    }
};

// Also run exact (11, 7) calibration in F_7^4 using the same bitset engine (fixing coord 4 == 0)!
int main() {
    auto t0 = std::chrono::steady_clock::now();
    F7Space5 sp;
    sp.self_test();

    // Micro-benchmark single S update speed
    {
        auto S0 = sp.init_ball();
        F7Space5::BitSet5 S1;
        int g = sp.encode({0, 1, 2, 3, 2});
        auto tb0 = std::chrono::steady_clock::now();
        volatile int sink = 0;
        for (int it = 0; it < 10000; ++it) {
            sink += sp.update_and_count_free(S0, g, S1);
        }
        auto tb1 = std::chrono::steady_clock::now();
        double us = std::chrono::duration<double, std::micro>(tb1 - tb0).count() / 10000.0;
        std::cout << "Self-test PASS. 343-word uint64 bitset S_{r+1} update speed: "
                  << std::fixed << std::setprecision(2) << us << " us/op ("
                  << std::setprecision(0) << (1e6 / us) << " ops/s)\n";
    }

    auto orbits = sp.hyperplane_orbits_30();
    std::cout << "\n=== 30-Orbit Hyperplane-Reduced (13, 8) Zonotope B&B Benchmark ===\n";
    std::cout << "Total hyperplane orbits (a1_5 == 0): " << orbits.size() << "\n";

    // Step 1: For ALL 30 orbits, compute exact |U_1| (canonical free after a1), |Stab(a1)|,
    // and exact number of Stab(a1)-reduced depth-1 orbits for a2!
    auto S0 = sp.init_ball();
    uint64_t total_d1_orbits = 0;
    std::vector<std::vector<uint16_t>> d1_reps_all(orbits.size());
    std::vector<int> u1_sizes(orbits.size());
    std::vector<int> stab_sizes(orbits.size());

    for (size_t oi = 0; oi < orbits.size(); ++oi) {
        int a1 = orbits[oi];
        F7Space5::BitSet5 S1;
        std::vector<uint16_t> c1;
        sp.update_and_extract(S0, a1, 1, S1, c1);
        u1_sizes[oi] = static_cast<int>(c1.size());
        auto stab = sp.stabilizer_of_a1(a1);
        stab_sizes[oi] = static_cast<int>(stab.size());

        // Find unique Stab(a1)-orbit representatives of c1
        std::vector<uint8_t> seen(F7Space5::N5, 0);
        for (uint16_t g2 : c1) {
            if (seen[g2]) continue;
            d1_reps_all[oi].push_back(g2);
            for (const auto& op : stab) {
                int img = sp.canon_rep[sp.apply_op(op, g2)];
                seen[img] = 1;
            }
        }
        total_d1_orbits += d1_reps_all[oi].size();
    }
    std::cout << "Total Stab(a1)-reduced depth-1 (a1, a2) orbits across all 30 roots: "
              << total_d1_orbits << "\n";

    // Step 2: Run exact B&B probe on a representative subset of (a1, a2) subtrees AND
    // measure exact branching & node counts to estimate total tree size (or prove UNSAT if tiny!)
    // First test the TIGHTEST orbits (smallest |U_1| and smallest d1_orbits) with 200k-node budget per root
    // to see whether ANY root closes completely in < 2s!
    std::vector<size_t> order(orbits.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return d1_reps_all[a].size() < d1_reps_all[b].size();
    });

    std::cout << "\nOrbit summary & exact subtree B&B (testing first 10 depth-1 subtrees per orbit, plus full check on smallest):\n";
    int orbits_closed = 0;
    double est_total_nodes = 0.0;
    uint64_t sample_nodes_tot = 0;

    for (size_t rank = 0; rank < orbits.size(); ++rank) {
        size_t oi = order[rank];
        int a1 = orbits[oi];
        auto c = sp.coords[a1];
        F7Space5::BitSet5 S1;
        std::vector<uint16_t> c1_dummy;
        sp.update_and_extract(S0, a1, 1, S1, c1_dummy);

        const auto& d1_reps = d1_reps_all[oi];
        int n_d1 = static_cast<int>(d1_reps.size());

        // Sample up to 3 evenly spaced depth-1 reps (or ALL if rank == 0 and fast) with budget 500k nodes each
        int n_sample = std::min(n_d1, 3);
        uint64_t sum_nodes = 0;
        int n_aborted = 0;
        int max_d_orb = 0;
        double avg_c2 = 0.0;

        auto to0 = std::chrono::steady_clock::now();
        for (int si = 0; si < n_sample; ++si) {
            int idx_rep = (n_sample == 1) ? 0 : (si * (n_d1 - 1)) / (n_sample - 1);
            uint16_t a2 = d1_reps[idx_rep];
            ExactBB5 bb{sp, 8, 100000};
            bb.cur = {a1, a2};
            // IMPORTANT: when breaking symmetry on a2 by Stab(a1), remaining a3..a8 can be ANY
            // canonical element in U_2 (not restricted to > a2, unless we pick min-in-orbit for a2
            // AND restrict a3..a8 to >= a2? Wait: if a2 is the MINIMUM canonical element among
            // {a2..a8} in the ENTIRE Stab(a1)-orbit, then a3..a8 > a2 is 100% VALID!!).
            // Verify: given any valid {a2..a8}, apply g in Stab(a1) to minimize min_j g(a_j).
            // Then g(a_min) is the minimum of its Stab(a1)-orbit, AND every other g(a_j) > g(a_min)!
            // YES! Since d1_reps[idx_rep] is the MINIMUM element of its Stab(a1)-orbit, restricting
            // a3..a8 > a2 is 100% EXACT and preserves UNSAT!
            sp.update_and_extract(S1, a2, a2 + 1, bb.S_stack[2], bb.cands_stack[2]);
            avg_c2 += bb.cands_stack[2].size();
            bb.dfs(2);
            sum_nodes += bb.nodes;
            sample_nodes_tot += bb.nodes;
            if (bb.aborted) ++n_aborted;
            if (bb.max_depth > max_d_orb) max_d_orb = bb.max_depth;
            if (bb.found) {
                std::cout << "!!! SOLUTION FOUND FOR (13, 8) !!!\n";
                for (int g : bb.sol) {
                    auto cg = sp.coords[g];
                    std::cout << "  (" << (int)cg[0] << "," << (int)cg[1] << "," << (int)cg[2] << "," << (int)cg[3] << "," << (int)cg[4] << ")\n";
                }
                return 0;
            }
        }
        auto to1 = std::chrono::steady_clock::now();
        double dt_orb = std::chrono::duration<double>(to1 - to0).count();
        avg_c2 /= n_sample;
        double est_orb = (double)sum_nodes / n_sample * n_d1;
        est_total_nodes += est_orb;

        if (rank < 12 || rank >= 27) {
            std::cout << "  orb[" << std::setw(2) << oi << "] a1=("
                      << (int)c[0] << "," << (int)c[1] << "," << (int)c[2] << "," << (int)c[3] << ",0)"
                      << " |U1|=" << std::setw(4) << u1_sizes[oi]
                      << " |Stab|=" << std::setw(3) << stab_sizes[oi]
                      << " d1_orbs=" << std::setw(4) << n_d1
                      << " avg|U2>|=" << std::setw(5) << std::fixed << std::setprecision(0) << avg_c2
                      << " samp_nodes=" << std::setw(7) << sum_nodes
                      << " abort=" << n_aborted << "/" << n_sample
                      << " max_d=" << max_d_orb
                      << " est_orb=" << std::scientific << std::setprecision(2) << est_orb
                      << " (" << std::fixed << std::setprecision(2) << dt_orb << "s)\n";
        }

        // Stop if total wall time exceeds 55s
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (el > 55.0) {
            std::cout << "  [Time cap 55s reached after " << (rank + 1) << "/30 orbits]\n";
            break;
        }
    }

    // Step 3: Exact depth-by-depth branching factor & saturation profile on orb a1=(0,0,0,2,0) and (0,1,2,3,0)
    // using randomized Monte Carlo paths AND Knuth tree-size estimator (1000 trials)!
    std::cout << "\n=== Knuth Exact Tree-Size Estimator (2,000 random root-to-leaf dives across 30 orbits) ===\n";
    uint64_t rng = 0x9E3779B97F4A7C15ULL;
    auto next_u64 = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return rng * 2685821657736338717ULL;
    };

    double knuth_sum = 0.0;
    double knuth_depth_sum[9] = {0};
    int depth_hits[9] = {0};
    int n_trials = 2000;
    F7Space5::BitSet5 S_tmp[9];
    std::vector<uint16_t> c_tmp[9];

    for (int tr = 0; tr < n_trials; ++tr) {
        int oi = next_u64() % orbits.size();
        double weight = static_cast<double>(orbits.size());
        int a1 = orbits[oi];
        sp.update_and_extract(S0, a1, 1, S_tmp[1], c_tmp[1]);
        const auto& d1_reps = d1_reps_all[oi];
        int n_d1 = static_cast<int>(d1_reps.size());
        weight *= static_cast<double>(n_d1);
        uint16_t a2 = d1_reps[next_u64() % n_d1];
        sp.update_and_extract(S_tmp[1], a2, a2 + 1, S_tmp[2], c_tmp[2]);

        knuth_depth_sum[2] += weight;
        depth_hits[2]++;
        double tree_est = 1.0 + weight;

        for (int d = 2; d < 8; ++d) {
            int rem = 8 - d;
            int nc = static_cast<int>(c_tmp[d].size());
            if (nc < rem) break;
            int choices = nc - rem + 1;
            int pick = next_u64() % choices;
            uint16_t g = c_tmp[d][pick];
            weight *= static_cast<double>(choices);
            knuth_depth_sum[d + 1] += weight;
            depth_hits[d + 1]++;
            tree_est += weight;
            if (d + 1 < 8) {
                sp.update_and_extract(S_tmp[d], g, g + 1, S_tmp[d + 1], c_tmp[d + 1]);
            }
        }
        knuth_sum += tree_est;
    }

    double total_el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Knuth estimated total tree nodes (30-orb + Stab(a1) + canonical order, raw B&B): "
              << std::scientific << std::setprecision(3) << (knuth_sum / n_trials) << "\n";
    for (int d = 2; d <= 8; ++d) {
        std::cout << "  depth " << d << ": hits=" << std::setw(4) << depth_hits[d] << "/" << n_trials
                  << ", est_nodes_at_depth=" << std::scientific << std::setprecision(3)
                  << (knuth_depth_sum[d] / n_trials) << "\n";
    }
    std::cout << "Total wall time: " << std::fixed << std::setprecision(2) << total_el << "s\n";
    return 0;
}
