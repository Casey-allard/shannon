// Bit-Sliced / L1-Cached Cayley Quotient DLS (Dynamic Local Search + (1,2)/(2,3) Ejection)
// + Full-Torus Unfreeze Polisher for C_7^d / H (d = 5, 6, 7, 8)
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 quotient_dls_forge.cpp -o quotient_dls_forge

#include <immintrin.h>
#include <omp.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static inline int c7_dist(int a) {
    a = ((a % 7) + 7) % 7;
    return (a <= 3) ? a : (7 - a);
}

// Fast base-7 Cayley group Z_7^K (K <= 6, N = 7^K <= 117649)
struct CayleyQuotient {
    int D;          // original dimension
    int K;          // quotient dimension D - rank(H)
    int N;          // 7^K
    int H_size;     // 7^(D - K)
    std::vector<std::vector<int>> H_basis; // (D-K) x D in RREF
    std::vector<int> pivots;
    std::vector<int> free_cols;
    std::vector<std::vector<int>> H_elems; // all 7^(D-K) elements of H in Z_7^D

    // Cayley structure on Z_7^K
    int p7[8];
    std::vector<int> closed_nbr_coords; // flattened K-tuples for each closed neighbor offset (size closed_deg * K)
    int closed_deg;
    std::vector<uint64_t> is_adj_bits;  // bitset of size N: 1 iff diff u-v is closed neighbor (including 0)
    // Precomputed coordinate add/sub mod 7 for ultra-fast Cayley translation
    std::vector<std::array<uint8_t, 6>> coords; // coords[u] in Z_7^K

    bool build(int d, const std::vector<std::vector<int>>& basis_in) {
        D = d;
        int rank = (int)basis_in.size();
        K = D - rank;
        p7[0] = 1;
        for (int i = 1; i <= 7; ++i) p7[i] = p7[i - 1] * 7;
        N = p7[K];
        H_size = p7[rank];

        // RREF mod 7
        H_basis = basis_in;
        for (auto& row : H_basis)
            for (int& x : row) x = ((x % 7) + 7) % 7;

        pivots.clear();
        int r = 0;
        for (int c = 0; c < D && r < rank; ++c) {
            int piv = -1;
            for (int i = r; i < rank; ++i) {
                if (H_basis[i][c] != 0) { piv = i; break; }
            }
            if (piv == -1) continue;
            std::swap(H_basis[r], H_basis[piv]);
            static constexpr int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
            int inv = inv7[H_basis[r][c]];
            for (int j = 0; j < D; ++j) H_basis[r][j] = (H_basis[r][j] * inv) % 7;
            for (int i = 0; i < rank; ++i) {
                if (i != r && H_basis[i][c] != 0) {
                    int f = H_basis[i][c];
                    for (int j = 0; j < D; ++j)
                        H_basis[i][j] = (H_basis[i][j] - f * H_basis[r][j] + 49) % 7;
                }
            }
            pivots.push_back(c);
            ++r;
        }
        if ((int)pivots.size() < rank) return false;

        free_cols.clear();
        for (int c = 0; c < D; ++c) {
            if (std::find(pivots.begin(), pivots.end(), c) == pivots.end())
                free_cols.push_back(c);
        }

        // Enumerate all H elements & verify edge-freeness
        H_elems.clear();
        H_elems.reserve(H_size);
        for (int code = 0; code < H_size; ++code) {
            std::vector<int> h(D, 0);
            int tmp = code;
            for (int i = 0; i < rank; ++i) {
                int coef = tmp % 7;
                tmp /= 7;
                for (int j = 0; j < D; ++j) h[j] = (h[j] + coef * H_basis[i][j]) % 7;
            }
            if (code > 0) {
                int mx = 0;
                for (int j = 0; j < D; ++j) mx = std::max(mx, c7_dist(h[j]));
                if (mx <= 1) return false; // internal conflict!
            }
            H_elems.push_back(std::move(h));
        }

        // Build closed neighborhood in quotient Z_7^K from {-1, 0, 1}^D
        is_adj_bits.assign((N + 63) / 64, 0ULL);
        int n3 = 1;
        for (int j = 0; j < D; ++j) n3 *= 3;
        std::vector<int> reps;
        reps.reserve(n3);

        for (int m = 0; m < n3; ++m) {
            int delta[8];
            int tmp = m;
            for (int j = 0; j < D; ++j) {
                int t = tmp % 3;
                tmp /= 3;
                delta[j] = (t == 2) ? 6 : t; // {0, 1, 6} mod 7
            }
            // Reduce pivot coordinates to 0 using H_basis
            int id = 0;
            for (int k = 0; k < K; ++k) {
                int fc = free_cols[k];
                int val = delta[fc];
                for (int i = 0; i < rank; ++i) {
                    int t = delta[pivots[i]];
                    if (t != 0) val = (val - t * H_basis[i][fc] + 49) % 7;
                }
                id += val * p7[k];
            }
            if (!((is_adj_bits[id >> 6] >> (id & 63)) & 1ULL)) {
                is_adj_bits[id >> 6] |= (1ULL << (id & 63));
                reps.push_back(id);
            }
        }
        closed_deg = (int)reps.size();
        closed_nbr_coords.resize(closed_deg * K);
        for (int idx = 0; idx < closed_deg; ++idx) {
            int t = reps[idx];
            for (int k = 0; k < K; ++k) {
                closed_nbr_coords[idx * K + k] = t % 7;
                t /= 7;
            }
        }

        coords.resize(N);
        for (int u = 0; u < N; ++u) {
            int t = u;
            for (int k = 0; k < K; ++k) {
                coords[u][k] = (uint8_t)(t % 7);
                t /= 7;
            }
        }
        return true;
    }

    inline int sub_mod7(int u, int v) const {
        int id = 0;
        const auto& cu = coords[u];
        const auto& cv = coords[v];
        for (int k = 0; k < K; ++k) {
            int d = (int)cu[k] - (int)cv[k];
            if (d < 0) d += 7;
            id += d * p7[k];
        }
        return id;
    }

    inline int neg_vertex(int u) const {
        int id = 0;
        const auto& cu = coords[u];
        for (int k = 0; k < K; ++k) {
            int c = cu[k];
            id += (c == 0 ? 0 : (7 - c)) * p7[k];
        }
        return id;
    }

    inline bool is_closed_adj(int u, int v) const {
        int diff = sub_mod7(u, v);
        return (is_adj_bits[diff >> 6] >> (diff & 63)) & 1ULL;
    }

    template <typename Fn>
    inline void for_closed_nbrs(int u, Fn&& fn) const {
        const auto& cu = coords[u];
        const int* off = closed_nbr_coords.data();
        if (K == 4) {
            int u0 = cu[0], u1 = cu[1], u2 = cu[2], u3 = cu[3];
            for (int i = 0; i < closed_deg; ++i, off += 4) {
                int c0 = u0 + off[0]; if (c0 >= 7) c0 -= 7;
                int c1 = u1 + off[1]; if (c1 >= 7) c1 -= 7;
                int c2 = u2 + off[2]; if (c2 >= 7) c2 -= 7;
                int c3 = u3 + off[3]; if (c3 >= 7) c3 -= 7;
                fn(c0 + 7 * (c1 + 7 * (c2 + 7 * c3)));
            }
        } else if (K == 5) {
            int u0 = cu[0], u1 = cu[1], u2 = cu[2], u3 = cu[3], u4 = cu[4];
            for (int i = 0; i < closed_deg; ++i, off += 5) {
                int c0 = u0 + off[0]; if (c0 >= 7) c0 -= 7;
                int c1 = u1 + off[1]; if (c1 >= 7) c1 -= 7;
                int c2 = u2 + off[2]; if (c2 >= 7) c2 -= 7;
                int c3 = u3 + off[3]; if (c3 >= 7) c3 -= 7;
                int c4 = u4 + off[4]; if (c4 >= 7) c4 -= 7;
                fn(c0 + 7 * (c1 + 7 * (c2 + 7 * (c3 + 7 * c4))));
            }
        } else if (K == 6) {
            int u0 = cu[0], u1 = cu[1], u2 = cu[2], u3 = cu[3], u4 = cu[4], u5 = cu[5];
            for (int i = 0; i < closed_deg; ++i, off += 6) {
                int c0 = u0 + off[0]; if (c0 >= 7) c0 -= 7;
                int c1 = u1 + off[1]; if (c1 >= 7) c1 -= 7;
                int c2 = u2 + off[2]; if (c2 >= 7) c2 -= 7;
                int c3 = u3 + off[3]; if (c3 >= 7) c3 -= 7;
                int c4 = u4 + off[4]; if (c4 >= 7) c4 -= 7;
                int c5 = u5 + off[5]; if (c5 >= 7) c5 -= 7;
                fn(c0 + 7 * (c1 + 7 * (c2 + 7 * (c3 + 7 * (c4 + 7 * c5)))));
            }
        } else {
            for (int i = 0; i < closed_deg; ++i, off += K) {
                int id = 0;
                for (int k = 0; k < K; ++k) {
                    int ck = cu[k] + off[k];
                    if (ck >= 7) ck -= 7;
                    id += ck * p7[k];
                }
                fn(id);
            }
        }
    }

    // Lift quotient independent set R to full Z_7^D vertex IDs (size |R| * H_size)
    std::vector<int> lift_to_full(const std::vector<int>& R) const {
        std::vector<int> full;
        full.reserve(R.size() * H_size);
        for (int u : R) {
            int base_pt[8] = {0};
            for (int k = 0; k < K; ++k) base_pt[free_cols[k]] = coords[u][k];
            for (const auto& h : H_elems) {
                int id = 0;
                for (int j = 0; j < D; ++j) {
                    int cj = (base_pt[j] + h[j]) % 7;
                    id += cj * p7[j];
                }
                full.push_back(id);
            }
        }
        return full;
    }
};

// Dynamic Local Search (PLS / NuMWVC-style with vertex penalties, Tabu, O(1) (1,2)-swaps, (2,1)-forced ejection)
struct QuotientDLSSolver {
    const CayleyQuotient& Q;
    int N;
    std::vector<uint8_t> in_set;
    std::vector<uint16_t> conf_cnt;
    std::vector<uint32_t> xor_conf;
    std::vector<int> active;
    std::vector<int> active_pos;
    std::vector<int> free_list;
    std::vector<int> free_pos;
    std::vector<int> tight1_list; // vertices with conf_cnt == 1 and !in_set
    std::vector<int> tight1_pos;
    std::vector<int> tight2_list; // vertices with conf_cnt == 2 and !in_set
    std::vector<int> tight2_pos;

    std::vector<uint32_t> pen;
    std::vector<int> tabu_until;

    QuotientDLSSolver(const CayleyQuotient& q)
        : Q(q), N(q.N), in_set(N, 0), conf_cnt(N, 0), xor_conf(N, 0),
          active_pos(N, -1), free_pos(N, -1), tight1_pos(N, -1), tight2_pos(N, -1),
          pen(N, 0), tabu_until(N, 0) {}

    inline void list_add(std::vector<int>& lst, std::vector<int>& pos, int u) {
        if (pos[u] == -1) {
            pos[u] = (int)lst.size();
            lst.push_back(u);
        }
    }
    inline void list_rem(std::vector<int>& lst, std::vector<int>& pos, int u) {
        int p = pos[u];
        if (p != -1) {
            int last = lst.back();
            lst[p] = last;
            pos[last] = p;
            lst.pop_back();
            pos[u] = -1;
        }
    }

    void reset() {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf_cnt.begin(), conf_cnt.end(), 0);
        std::fill(xor_conf.begin(), xor_conf.end(), 0);
        std::fill(active_pos.begin(), active_pos.end(), -1);
        std::fill(tight1_pos.begin(), tight1_pos.end(), -1);
        std::fill(tight2_pos.begin(), tight2_pos.end(), -1);
        std::fill(pen.begin(), pen.end(), 0);
        std::fill(tabu_until.begin(), tabu_until.end(), 0);
        active.clear();
        tight1_list.clear();
        tight2_list.clear();
        free_list.resize(N);
        for (int i = 0; i < N; ++i) {
            free_list[i] = i;
            free_pos[i] = i;
        }
    }

    inline void add_vertex(int u) {
        in_set[u] = 1;
        active_pos[u] = (int)active.size();
        active.push_back(u);
        Q.for_closed_nbrs(u, [&](int v) {
            uint16_t c = conf_cnt[v];
            if (c == 0) {
                list_rem(free_list, free_pos, v);
                if (!in_set[v]) list_add(tight1_list, tight1_pos, v);
            } else if (c == 1) {
                list_rem(tight1_list, tight1_pos, v);
                if (!in_set[v]) list_add(tight2_list, tight2_pos, v);
            } else if (c == 2) {
                list_rem(tight2_list, tight2_pos, v);
            }
            conf_cnt[v] = c + 1;
            xor_conf[v] ^= (uint32_t)u;
        });
    }

    inline void rem_vertex(int u) {
        in_set[u] = 0;
        int p = active_pos[u];
        int last = active.back();
        active[p] = last;
        active_pos[last] = p;
        active.pop_back();
        active_pos[u] = -1;
        Q.for_closed_nbrs(u, [&](int v) {
            uint16_t c = conf_cnt[v];
            conf_cnt[v] = c - 1;
            xor_conf[v] ^= (uint32_t)u;
            if (c == 1) {
                list_rem(tight1_list, tight1_pos, v);
                list_add(free_list, free_pos, v);
            } else if (c == 2) {
                list_rem(tight2_list, tight2_pos, v);
                if (!in_set[v]) list_add(tight1_list, tight1_pos, v);
            } else if (c == 3) {
                if (!in_set[v]) list_add(tight2_list, tight2_pos, v);
            }
        });
    }

    // Fill all free vertices, preferring lowest penalty (and respecting chiral if requested)
    void fill_free(std::mt19937_64& rng, bool enforce_chiral) {
        while (!free_list.empty()) {
            // Sample up to 8 candidates from free_list and pick lowest pen
            int best_u = -1;
            uint32_t best_p = 0xFFFFFFFFU;
            int sz = (int)free_list.size();
            int nsamp = std::min(sz, 8);
            for (int s = 0; s < nsamp; ++s) {
                int u = free_list[(sz <= 8) ? s : (int)(rng() % sz)];
                if (enforce_chiral) {
                    int nu = Q.neg_vertex(u);
                    if (nu == u || in_set[nu]) continue;
                }
                if (pen[u] < best_p) {
                    best_p = pen[u];
                    best_u = u;
                }
            }
            if (best_u == -1) {
                // Full scan for chiral-safe free vertex
                bool found = false;
                for (int u : free_list) {
                    int nu = Q.neg_vertex(u);
                    if (nu != u && !in_set[nu]) {
                        add_vertex(u);
                        found = true;
                        break;
                    }
                }
                if (!found) break;
            } else {
                add_vertex(best_u);
            }
        }
    }

    // Force-insert a tight2 vertex y (conf_cnt[y]==2): evicts its 2 blockers!
    bool force_insert_tight2(int y, int iter, bool enforce_chiral) {
        if (enforce_chiral) {
            int ny = Q.neg_vertex(y);
            if (ny == y || in_set[ny]) return false;
        }
        int b1 = -1, b2 = -1;
        Q.for_closed_nbrs(y, [&](int v) {
            if (in_set[v]) {
                if (b1 == -1) b1 = v;
                else b2 = v;
            }
        });
        if (b1 == -1 || b2 == -1) return false;
        rem_vertex(b1);
        rem_vertex(b2);
        tabu_until[b1] = iter + 7;
        tabu_until[b2] = iter + 7;
        add_vertex(y);
        return true;
    }

    std::vector<int> solve(uint64_t seed, int max_steps, bool enforce_chiral = false) {
        std::mt19937_64 rng(seed);
        reset();
        fill_free(rng, enforce_chiral);
        std::vector<int> best = active;

        int plateau_steps = 0;
        int max_plateau = 12;
        int pen_delay = 0;

        for (int step = 1; step <= max_steps; ++step) {
            // 1. Check for (1,2)-swap! Sample tight1 vertices or scan active
            bool improved = false;
            if (!tight1_list.empty()) {
                // Group a quick sample of tight1 by their unique blocker x = xor_conf[y]!
                // Even faster: pick a random tight1 y, find its blocker x, scan closed nbrs of x for another tight1 z not adj to y!
                // Actually: test 16 random tight1 vertices for instant (1,2) upgrade!
                int ntry = std::min((int)tight1_list.size(), 24);
                for (int t = 0; t < ntry; ++t) {
                    int y = tight1_list[rng() % tight1_list.size()];
                    if (enforce_chiral) {
                        int ny = Q.neg_vertex(y);
                        if (ny == y || in_set[ny]) continue;
                    }
                    int x = (int)xor_conf[y];
                    int z_found = -1;
                    Q.for_closed_nbrs(x, [&](int z) {
                        if (z_found == -1 && z != y && z != x && conf_cnt[z] == 1 && !Q.is_closed_adj(y, z)) {
                            if (!enforce_chiral || (Q.neg_vertex(z) != z && !in_set[Q.neg_vertex(z)] && Q.neg_vertex(z) != y))
                                z_found = z;
                        }
                    });
                    if (z_found != -1) {
                        rem_vertex(x);
                        add_vertex(y);
                        add_vertex(z_found);
                        fill_free(rng, enforce_chiral);
                        improved = true;
                        plateau_steps = 0;
                        if (active.size() > best.size()) {
                            best = active;
                        }
                        break;
                    }
                }
            }
            if (improved) continue;

            // 2. Plateau (1,1)-swap guided by minimum penalty in tight1_list (non-tabu)
            if (plateau_steps < max_plateau && !tight1_list.empty()) {
                int best_y = -1;
                uint32_t best_p = 0xFFFFFFFFU;
                int sz = (int)tight1_list.size();
                int nsamp = std::min(sz, 32);
                for (int s = 0; s < nsamp; ++s) {
                    int y = tight1_list[rng() % sz];
                    if (tabu_until[y] > step) continue;
                    if (enforce_chiral) {
                        int ny = Q.neg_vertex(y);
                        if (ny == y || in_set[ny]) continue;
                    }
                    if (pen[y] < best_p) {
                        best_p = pen[y];
                        best_y = y;
                    }
                }
                if (best_y != -1) {
                    int x = (int)xor_conf[best_y];
                    rem_vertex(x);
                    tabu_until[x] = step + 5 + (int)(rng() % 5);
                    add_vertex(best_y);
                    fill_free(rng, enforce_chiral);
                    ++plateau_steps;
                    if (active.size() > best.size()) {
                        best = active;
                        plateau_steps = 0;
                    }
                    continue;
                }
            }

            // 3. Local optimum reached -> Update DLS penalties & perform surgical (2,1)-perturbation!
            for (int x : active) pen[x]++;
            ++pen_delay;
            if (pen_delay >= 40) {
                pen_delay = 0;
                for (int i = 0; i < N; ++i) pen[i] >>= 1;
            }
            plateau_steps = 0;

            // Surgical perturbation: pick a low-penalty tight2 vertex (evicts 2 blockers -> triggers (2,3) cascade!)
            if (!tight2_list.empty() && (rng() % 10 < 8)) {
                int best_y = -1;
                uint32_t best_p = 0xFFFFFFFFU;
                int sz = (int)tight2_list.size();
                int nsamp = std::min(sz, 32);
                for (int s = 0; s < nsamp; ++s) {
                    int y = tight2_list[rng() % sz];
                    if (tabu_until[y] > step) continue;
                    if (pen[y] < best_p) {
                        best_p = pen[y];
                        best_y = y;
                    }
                }
                if (best_y != -1 && force_insert_tight2(best_y, step, enforce_chiral)) {
                    fill_free(rng, enforce_chiral);
                    if (active.size() > best.size()) best = active;
                    continue;
                }
            }
            // Fallback perturbation: drop 2-3 highest-penalty active vertices and refill
            int k_drop = std::min((int)active.size(), 2 + (int)(rng() % 3));
            for (int d = 0; d < k_drop; ++d) {
                int x = active[rng() % active.size()];
                rem_vertex(x);
                tabu_until[x] = step + 4;
            }
            fill_free(rng, enforce_chiral);
            if (active.size() > best.size()) best = active;
        }
        return best;
    }
};

// ==============================================================================
// Full-Torus DLS Polisher (Unfreeze lifted quotient set on full C_7^D!)
// ==============================================================================
template <int D>
struct FullTorusDLS {
    static constexpr int N = (D == 5) ? 16807 : ((D == 6) ? 117649 : 823543);
    int p7[D];
    std::vector<uint8_t> in_set;
    std::vector<uint16_t> conf_cnt;
    std::vector<uint32_t> xor_conf;
    std::vector<int> active, active_pos;
    std::vector<int> free_list, free_pos;
    std::vector<int> tight1_list, tight1_pos;
    std::vector<uint32_t> pen;
    std::vector<int> tabu_until;

    FullTorusDLS()
        : in_set(N, 0), conf_cnt(N, 0), xor_conf(N, 0),
          active_pos(N, -1), free_pos(N, -1), tight1_pos(N, -1),
          pen(N, 0), tabu_until(N, 0) {
        p7[0] = 1;
        for (int j = 1; j < D; ++j) p7[j] = p7[j - 1] * 7;
    }

    inline void list_add(std::vector<int>& lst, std::vector<int>& pos, int u) {
        if (pos[u] == -1) { pos[u] = (int)lst.size(); lst.push_back(u); }
    }
    inline void list_rem(std::vector<int>& lst, std::vector<int>& pos, int u) {
        int p = pos[u];
        if (p != -1) {
            int last = lst.back();
            lst[p] = last; pos[last] = p;
            lst.pop_back(); pos[u] = -1;
        }
    }

    inline int neg_id(int u) const {
        int res = 0, t = u;
        for (int j = 0; j < D; ++j) {
            int c = t % 7; t /= 7;
            res += (c == 0 ? 0 : (7 - c)) * p7[j];
        }
        return res;
    }

    inline bool conflict(int u, int v) const {
        for (int j = 0; j < D; ++j) {
            int d = std::abs(((u / p7[j]) % 7) - ((v / p7[j]) % 7));
            if (d > 3) d = 7 - d;
            if (d >= 2) return false;
        }
        return true;
    }

    template <typename Fn>
    inline void for_closed_nbrs(int u, Fn&& fn) const {
        int vals[D][3];
        int tmp = u;
        for (int j = 0; j < D; ++j) {
            int x = tmp % 7; tmp /= 7;
            vals[j][0] = x * p7[j];
            vals[j][1] = ((x == 6) ? 0 : (x + 1)) * p7[j];
            vals[j][2] = ((x == 0) ? 6 : (x - 1)) * p7[j];
        }
        if constexpr (D == 5) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int e=0;e<3;++e)
            for (int f=0;f<3;++f) for (int g=0;g<3;++g)
                fn(vals[0][a]+vals[1][b]+vals[2][e]+vals[3][f]+vals[4][g]);
        } else if constexpr (D == 6) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int e=0;e<3;++e)
            for (int f=0;f<3;++f) for (int g=0;g<3;++g) for (int h=0;h<3;++h)
                fn(vals[0][a]+vals[1][b]+vals[2][e]+vals[3][f]+vals[4][g]+vals[5][h]);
        } else if constexpr (D == 7) {
            for (int a=0;a<3;++a) for (int b=0;b<3;++b) for (int e=0;e<3;++e)
            for (int f=0;f<3;++f) for (int g=0;g<3;++g) for (int h=0;h<3;++h) for (int k=0;k<3;++k)
                fn(vals[0][a]+vals[1][b]+vals[2][e]+vals[3][f]+vals[4][g]+vals[5][h]+vals[6][k]);
        }
    }

    void reset() {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf_cnt.begin(), conf_cnt.end(), 0);
        std::fill(xor_conf.begin(), xor_conf.end(), 0);
        std::fill(active_pos.begin(), active_pos.end(), -1);
        std::fill(tight1_pos.begin(), tight1_pos.end(), -1);
        std::fill(pen.begin(), pen.end(), 0);
        std::fill(tabu_until.begin(), tabu_until.end(), 0);
        active.clear(); tight1_list.clear();
        free_list.resize(N);
        for (int i = 0; i < N; ++i) { free_list[i] = i; free_pos[i] = i; }
    }

    inline void add_vertex(int u) {
        in_set[u] = 1;
        active_pos[u] = (int)active.size();
        active.push_back(u);
        for_closed_nbrs(u, [&](int v) {
            uint16_t c = conf_cnt[v];
            if (c == 0) {
                list_rem(free_list, free_pos, v);
                if (!in_set[v]) list_add(tight1_list, tight1_pos, v);
            } else if (c == 1) {
                list_rem(tight1_list, tight1_pos, v);
            }
            conf_cnt[v] = c + 1;
            xor_conf[v] ^= (uint32_t)u;
        });
    }

    inline void rem_vertex(int u) {
        in_set[u] = 0;
        int p = active_pos[u];
        int last = active.back();
        active[p] = last; active_pos[last] = p;
        active.pop_back(); active_pos[u] = -1;
        for_closed_nbrs(u, [&](int v) {
            uint16_t c = conf_cnt[v];
            conf_cnt[v] = c - 1;
            xor_conf[v] ^= (uint32_t)u;
            if (c == 1) {
                list_rem(tight1_list, tight1_pos, v);
                list_add(free_list, free_pos, v);
            } else if (c == 2) {
                if (!in_set[v]) list_add(tight1_list, tight1_pos, v);
            }
        });
    }

    void fill_free(std::mt19937_64& rng, bool enforce_chiral) {
        while (!free_list.empty()) {
            int best_u = -1;
            uint32_t best_p = 0xFFFFFFFFU;
            int sz = (int)free_list.size();
            int nsamp = std::min(sz, 8);
            for (int s = 0; s < nsamp; ++s) {
                int u = free_list[(sz <= 8) ? s : (int)(rng() % sz)];
                if (enforce_chiral && (neg_id(u) == u || in_set[neg_id(u)])) continue;
                if (pen[u] < best_p) { best_p = pen[u]; best_u = u; }
            }
            if (best_u == -1) {
                bool found = false;
                for (int u : free_list) {
                    if (neg_id(u) != u && !in_set[neg_id(u)]) { add_vertex(u); found = true; break; }
                }
                if (!found) break;
            } else {
                add_vertex(best_u);
            }
        }
    }

    std::vector<int> polish(const std::vector<int>& init, uint64_t seed, int max_steps, bool enforce_chiral) {
        std::mt19937_64 rng(seed);
        reset();
        for (int u : init) {
            if (conf_cnt[u] == 0) {
                if (!enforce_chiral || (neg_id(u) != u && !in_set[neg_id(u)]))
                    add_vertex(u);
            }
        }
        fill_free(rng, enforce_chiral);
        std::vector<int> best = active;
        int plateau = 0;
        int pen_delay = 0;

        for (int step = 1; step <= max_steps; ++step) {
            bool imp = false;
            if (!tight1_list.empty()) {
                int ntry = std::min((int)tight1_list.size(), 24);
                for (int t = 0; t < ntry; ++t) {
                    int y = tight1_list[rng() % tight1_list.size()];
                    if (enforce_chiral && (neg_id(y) == y || in_set[neg_id(y)])) continue;
                    int x = (int)xor_conf[y];
                    int z_found = -1;
                    for_closed_nbrs(x, [&](int z) {
                        if (z_found == -1 && z != y && z != x && conf_cnt[z] == 1 && !conflict(y, z)) {
                            if (!enforce_chiral || (neg_id(z) != z && !in_set[neg_id(z)] && neg_id(z) != y))
                                z_found = z;
                        }
                    });
                    if (z_found != -1) {
                        rem_vertex(x);
                        add_vertex(y);
                        add_vertex(z_found);
                        fill_free(rng, enforce_chiral);
                        imp = true; plateau = 0;
                        if (active.size() > best.size()) best = active;
                        break;
                    }
                }
            }
            if (imp) continue;

            if (plateau < 16 && !tight1_list.empty()) {
                int best_y = -1;
                uint32_t best_p = 0xFFFFFFFFU;
                int sz = (int)tight1_list.size();
                for (int s = 0; s < std::min(sz, 32); ++s) {
                    int y = tight1_list[rng() % sz];
                    if (tabu_until[y] > step) continue;
                    if (enforce_chiral && (neg_id(y) == y || in_set[neg_id(y)])) continue;
                    if (pen[y] < best_p) { best_p = pen[y]; best_y = y; }
                }
                if (best_y != -1) {
                    int x = (int)xor_conf[best_y];
                    rem_vertex(x);
                    tabu_until[x] = step + 6 + (int)(rng() % 5);
                    add_vertex(best_y);
                    fill_free(rng, enforce_chiral);
                    ++plateau;
                    if (active.size() > best.size()) { best = active; plateau = 0; }
                    continue;
                }
            }

            for (int x : active) pen[x]++;
            if (++pen_delay >= 50) { pen_delay = 0; for (int i = 0; i < N; ++i) pen[i] >>= 1; }
            plateau = 0;

            // Local ball kick: drop 2-3 nearby active vertices around a random active vertex
            int c0 = active[rng() % active.size()];
            int drop_cnt = 0;
            std::vector<int> near;
            for_closed_nbrs(c0, [&](int v) {
                if (conf_cnt[v] == 2) {
                    // Find a neighbor of c0 that also has another blocker
                }
            });
            // Simpler & super effective: pick random active vertex, drop it + 1-2 closest active vertices
            rem_vertex(c0);
            tabu_until[c0] = step + 5;
            // Find 1-2 active vertices at L_inf distance 2 from c0
            int cc[D]; int t = c0;
            for (int j = 0; j < D; ++j) { cc[j] = t % 7; t /= 7; }
            for (int tries = 0; tries < 200 && drop_cnt < 2; ++tries) {
                int u = active[rng() % active.size()];
                int tu = u, dmax = 0;
                for (int j = 0; j < D; ++j) {
                    int d = std::abs((tu % 7) - cc[j]);
                    if (d > 3) d = 7 - d;
                    if (d > dmax) dmax = d;
                    tu /= 7;
                }
                if (dmax <= 2) {
                    rem_vertex(u);
                    tabu_until[u] = step + 5;
                    ++drop_cnt;
                }
            }
            fill_free(rng, enforce_chiral);
            if (active.size() > best.size()) best = active;
        }
        return best;
    }
};

template <int D>
bool verify_full(const std::vector<int>& S, int& chiral_ov) {
    int p7[D]; p7[0] = 1;
    for (int j = 1; j < D; ++j) p7[j] = p7[j - 1] * 7;
    int m = (int)S.size();
    std::vector<std::array<uint8_t, D>> pts(m);
    std::vector<uint8_t> seen(p7[D - 1] * 7, 0);
    for (int i = 0; i < m; ++i) {
        if (S[i] < 0 || S[i] >= (int)seen.size() || seen[S[i]]) return false;
        seen[S[i]] = 1;
        int t = S[i];
        for (int j = 0; j < D; ++j) { pts[i][j] = t % 7; t /= 7; }
    }
    chiral_ov = 0;
    for (int i = 0; i < m; ++i) {
        int neg = 0;
        for (int j = 0; j < D; ++j) neg += (pts[i][j] == 0 ? 0 : (7 - pts[i][j])) * p7[j];
        if (seen[neg]) ++chiral_ov;
    }
    for (int i = 0; i < m; ++i) {
        for (int k = i + 1; k < m; ++k) {
            bool conf = true;
            for (int j = 0; j < D; ++j) {
                int d = std::abs((int)pts[i][j] - (int)pts[k][j]);
                if (d > 3) d = 7 - d;
                if (d >= 2) { conf = false; break; }
            }
            if (conf) return false;
        }
    }
    return true;
}

template <int D>
void save_witness(const std::string& path, const std::vector<int>& S, const std::string& meta) {
    std::ofstream out(path);
    out << "{\n  \"d\": " << D << ",\n  \"size\": " << S.size() << ",\n  \"meta\": \"" << meta << "\",\n  \"vertices\": [\n";
    for (size_t i = 0; i < S.size(); ++i) {
        int t = S[i];
        out << "    [";
        for (int j = 0; j < D; ++j) {
            out << (t % 7) << (j + 1 < D ? "," : "");
            t /= 7;
        }
        out << "]" << (i + 1 < S.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
}

// Run multi-start parallel DLS on a Cayley quotient, then unfreeze best on full torus!
template <int D>
void attack_quotient(const std::string& label, const std::vector<std::vector<int>>& basis,
                     int q_restarts, int q_steps, int polish_restarts, int polish_steps,
                     bool enforce_chiral, int save_thresh, const std::string& out_path) {
    CayleyQuotient Q;
    if (!Q.build(D, basis)) {
        printf("  [SKIP %s] invalid/conflicting subgroup\n", label.c_str());
        return;
    }
    std::vector<int> best_q;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int r = 0; r < q_restarts; ++r) {
        QuotientDLSSolver solver(Q);
        auto sol = solver.solve(100003ULL * (r + 1) + 997ULL * Q.closed_deg + D, q_steps, enforce_chiral);
        #pragma omp critical
        {
            if (sol.size() > best_q.size()) best_q = std::move(sol);
        }
    }
    int q_sz = (int)best_q.size();
    int lifted_sz = q_sz * Q.H_size;
    auto lifted = Q.lift_to_full(best_q);
    int lift_ch = -1;
    bool ok_lift = verify_full<D>(lifted, lift_ch);

    // Unfreeze on full torus!
    std::vector<int> best_pol = lifted;
    if (polish_restarts > 0 && polish_steps > 0) {
        #pragma omp parallel for schedule(dynamic, 1)
        for (int r = 0; r < polish_restarts; ++r) {
            FullTorusDLS<D> pol;
            auto res = pol.polish(lifted, 777777ULL * (r + 1) + lifted_sz, polish_steps, enforce_chiral);
            #pragma omp critical
            {
                if (res.size() > best_pol.size()) best_pol = std::move(res);
            }
        }
    }
    int pol_ch = -1;
    bool ok_pol = verify_full<D>(best_pol, pol_ch);
    double rate = std::pow((double)best_pol.size(), 1.0 / D);
    printf("  [%s] |H|=%2d |Q|=%6d deg=%4d -> q_best=%3d (lift=%4d, ok=%d, ch=%d) -> UNFREEZE=%4d (rate=%.6f, ok=%d, |S∩-S|=%d)\n",
           label.c_str(), Q.H_size, Q.N, Q.closed_deg - 1, q_sz, lifted_sz, (int)ok_lift, lift_ch,
           (int)best_pol.size(), rate, (int)ok_pol, pol_ch);
    fflush(stdout);
    if (ok_pol && (int)best_pol.size() >= save_thresh) {
        save_witness<D>(out_path, best_pol, label);
    }
}

int main(int argc, char** argv) {
    int mode = (argc > 1) ? std::atoi(argv[1]) : 5;
    std::string dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/";

    if (mode == 5 || mode == 0) {
        printf("\n=== CALIBRATION d=5: ALL 4 Full-Support 1D Quotients (|H|=7, |Q|=2401) + Unfreeze ===\n");
        fflush(stdout);
        std::vector<std::pair<std::string, std::vector<int>>> vecs5 = {
            {"d5_11112", {1,1,1,1,2}},
            {"d5_11122", {1,1,1,2,2}},
            {"d5_11123", {1,1,1,2,3}},
            {"d5_11223", {1,1,2,2,3}},
            {"d5_01122", {0,1,1,2,2}},
        };
        for (auto& [nm, v] : vecs5) {
            attack_quotient<5>(nm, {v}, 24, 30000, 12, 30000, false, 365, dir + nm + "_best.json");
        }
    }

    if (mode == 6 || mode == 0) {
        printf("\n=== STRIKE d=6: ALL 6 Full-Support 1D Quotients (|H|=7, |Q|=16807) + Chiral + Unfreeze ===\n");
        fflush(stdout);
        std::vector<std::pair<std::string, std::vector<int>>> vecs6 = {
            {"d6_111112", {1,1,1,1,1,2}},
            {"d6_111122", {1,1,1,1,2,2}},
            {"d6_111222", {1,1,1,2,2,2}},
            {"d6_111123", {1,1,1,1,2,3}},
            {"d6_111223", {1,1,1,2,2,3}},
            {"d6_112233", {1,1,2,2,3,3}},
        };
        for (auto& [nm, v] : vecs6) {
            attack_quotient<6>(nm, {v}, 12, 15000, 6, 15000, false, 1110, dir + nm + "_best.json");
        }
        printf("\n=== STRIKE d=6: Full-Support 2D Quotients (|H|=49, |Q|=2401) + Unfreeze ===\n");
        fflush(stdout);
        // Generate diverse full-support 2D edge-free subspaces (no zero columns!)
        std::mt19937_64 rng(2026);
        int tested = 0;
        for (int tries = 0; tries < 500 && tested < 16; ++tries) {
            std::vector<int> v1(6), v2(6);
            for (int j = 0; j < 6; ++j) {
                v1[j] = (tries < 250) ? (std::array<int,5>{0,1,2,5,6}[rng()%5]) : (int)(rng()%7);
                v2[j] = (tries < 250) ? (std::array<int,5>{0,1,2,5,6}[rng()%5]) : (int)(rng()%7);
            }
            bool full_sup = true;
            for (int j = 0; j < 6; ++j) if (v1[j] == 0 && v2[j] == 0) full_sup = false;
            if (!full_sup) continue;
            CayleyQuotient Qtest;
            if (!Qtest.build(6, {v1, v2})) continue;
            if (Qtest.closed_deg - 1 > 680) continue; // prefer dense touching sublattices!
            ++tested;
            std::string nm = "d6_2d_" + std::to_string(tested);
            attack_quotient<6>(nm, {v1, v2}, 24, 30000, 6, 15000, false, 1110, dir + nm + "_best.json");
        }
    }

    if (mode == 7) {
        printf("\n=== STRIKE d=7: Full-Support 2D Quotients (|H|=49, |Q|=16807) Chiral & General + Unfreeze ===\n");
        fflush(stdout);
        std::mt19937_64 rng(70707);
        int tested = 0;
        for (int tries = 0; tries < 1000 && tested < 12; ++tries) {
            std::vector<int> v1(7), v2(7);
            for (int j = 0; j < 7; ++j) {
                v1[j] = (tries < 500) ? (std::array<int,5>{0,1,2,5,6}[rng()%5]) : (int)(rng()%7);
                v2[j] = (tries < 500) ? (std::array<int,5>{0,1,2,5,6}[rng()%5]) : (int)(rng()%7);
            }
            bool full_sup = true;
            for (int j = 0; j < 7; ++j) if (v1[j] == 0 && v2[j] == 0) full_sup = false;
            if (!full_sup) continue;
            CayleyQuotient Qtest;
            if (!Qtest.build(7, {v1, v2})) continue;
            if (Qtest.closed_deg - 1 > 2050) continue;
            ++tested;
            std::string nm = "d7_2d_" + std::to_string(tested);
            attack_quotient<7>(nm, {v1, v2}, 12, 12000, 4, 8000, true, 3431, dir + nm + "_chiral.json");
            attack_quotient<7>(nm + "_gen", {v1, v2}, 12, 12000, 4, 8000, false, 3687, dir + nm + "_gen.json");
        }
    }
    return 0;
}
