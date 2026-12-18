// Subgroup-Descent Ladder Forge for C_7^d (d = 6, 7, 8)
// Level-by-level hierarchical unfreezing:
//   d=6: |H|=49 (|Q|=2,401) -> |H|=7 (|Q|=16,807) -> Full Torus (117,649)
//   d=7: |H|=343 (|Q|=2,401) -> |H|=49 (|Q|=16,807) -> |H|=7 (|Q|=117,649) -> Full Torus (823,543)
//   d=8: |H|=2401 (|Q|=2,401) -> |H|=343 (|Q|=16,807) -> |H|=49 (|Q|=117,649)
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 subgroup_ladder_forge.cpp -o subgroup_ladder_forge

#include <immintrin.h>
#include <omp.h>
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
#include <random>
#include <string>
#include <vector>

static inline int c7_dist(int a) {
    a = ((a % 7) + 7) % 7;
    return (a <= 3) ? a : (7 - a);
}

static constexpr int INV7[7] = {0, 1, 4, 5, 2, 3, 6};

struct CayleyQuotient {
    int D = 0;
    int K = 0; // quotient dimension (<= 6)
    int N = 0; // 7^K
    int H_size = 0;
    int p7[10];
    std::vector<std::vector<int>> H_basis; // (D-K) x D in RREF
    std::vector<int> pivots;
    std::vector<int> free_cols;
    std::vector<std::vector<int>> H_elems; // all H_size elements in Z_7^D

    std::vector<int> closed_nbr_coords; // closed_deg * K
    int closed_deg = 0;
    std::vector<uint64_t> is_adj_bits;
    std::vector<std::array<uint8_t, 7>> coords;

    bool build(int d, const std::vector<std::vector<int>>& basis_in, bool require_full_support = true) {
        D = d;
        int rank = (int)basis_in.size();
        K = D - rank;
        if (K < 1 || K > 6) return false;
        p7[0] = 1;
        for (int i = 1; i < 10; ++i) p7[i] = p7[i - 1] * 7;
        N = p7[K];
        H_size = p7[rank];

        H_basis = basis_in;
        for (auto& row : H_basis)
            for (int& x : row) x = ((x % 7) + 7) % 7;

        if (require_full_support) {
            for (int c = 0; c < D; ++c) {
                bool nz = false;
                for (int r = 0; r < rank; ++r) if (H_basis[r][c] != 0) nz = true;
                if (!nz) return false;
            }
        }

        // RREF mod 7
        pivots.clear();
        int r = 0;
        for (int c = 0; c < D && r < rank; ++c) {
            int piv = -1;
            for (int i = r; i < rank; ++i) if (H_basis[i][c] != 0) { piv = i; break; }
            if (piv == -1) continue;
            std::swap(H_basis[r], H_basis[piv]);
            int inv = INV7[H_basis[r][c]];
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
                if (coef == 0) continue;
                for (int j = 0; j < D; ++j) h[j] = (h[j] + coef * H_basis[i][j]) % 7;
            }
            if (code > 0) {
                int mx = 0;
                for (int j = 0; j < D; ++j) mx = std::max(mx, c7_dist(h[j]));
                if (mx <= 1) return false;
            }
            H_elems.push_back(std::move(h));
        }

        // Build closed neighborhood in Z_7^K from {-1, 0, 1}^D
        is_adj_bits.assign((N + 63) / 64, 0ULL);
        int n3 = 1;
        for (int j = 0; j < D; ++j) n3 *= 3;
        std::vector<int> reps;
        reps.reserve(std::min(n3, N));

        int H_flat[6][8];
        for (int i = 0; i < rank; ++i)
            for (int k = 0; k < K; ++k)
                H_flat[i][k] = H_basis[i][free_cols[k]];

        for (int m = 0; m < n3; ++m) {
            int delta[9];
            int tmp = m;
            for (int j = 0; j < D; ++j) {
                int t = tmp % 3; tmp /= 3;
                delta[j] = (t == 2) ? 6 : t;
            }
            int id = 0;
            for (int k = 0; k < K; ++k) {
                int val = delta[free_cols[k]];
                for (int i = 0; i < rank; ++i) {
                    int t = delta[pivots[i]];
                    if (t != 0) val = (val - t * H_flat[i][k] + 49) % 7;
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

    // Project a vector x in Z_7^D to its quotient vertex ID in [0, N)
    int project(const std::vector<int>& x) const {
        int rank = (int)pivots.size();
        int id = 0;
        for (int k = 0; k < K; ++k) {
            int fc = free_cols[k];
            int val = ((x[fc] % 7) + 7) % 7;
            for (int i = 0; i < rank; ++i) {
                int t = ((x[pivots[i]] % 7) + 7) % 7;
                if (t != 0) val = (val - t * H_basis[i][fc] + 49) % 7;
            }
            id += val * p7[k];
        }
        return id;
    }

    // Lift quotient set R from this quotient Q_big (subgroup H_big) into a finer quotient Q_small (subgroup H_small subset H_big)!
    // Each u in R expands into |H_big| / |H_small| vertices of Q_small!
    std::vector<int> lift_to_finer(const std::vector<int>& R, const CayleyQuotient& Q_small) const {
        std::vector<uint8_t> seen(Q_small.N, 0);
        std::vector<int> out;
        out.reserve(R.size() * (H_size / Q_small.H_size));
        std::vector<int> pt(D, 0);
        for (int u : R) {
            std::fill(pt.begin(), pt.end(), 0);
            for (int k = 0; k < K; ++k) pt[free_cols[k]] = coords[u][k];
            for (const auto& h : H_elems) {
                std::vector<int> x(D);
                for (int j = 0; j < D; ++j) x[j] = (pt[j] + h[j]) % 7;
                int id = Q_small.project(x);
                if (!seen[id]) {
                    seen[id] = 1;
                    out.push_back(id);
                }
            }
        }
        return out;
    }

    // Lift quotient set R to explicit Z_7^D vertex coordinate vectors
    std::vector<std::array<uint8_t, 8>> lift_coords(const std::vector<int>& R) const {
        std::vector<std::array<uint8_t, 8>> out;
        out.reserve(R.size() * H_size);
        for (int u : R) {
            int base_pt[8] = {0};
            for (int k = 0; k < K; ++k) base_pt[free_cols[k]] = coords[u][k];
            for (const auto& h : H_elems) {
                std::array<uint8_t, 8> pt{};
                for (int j = 0; j < D; ++j) pt[j] = (uint8_t)((base_pt[j] + h[j]) % 7);
                out.push_back(pt);
            }
        }
        return out;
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
        }
    }
};

struct QuotientDLS {
    const CayleyQuotient& Q;
    int N;
    std::vector<uint8_t> in_set;
    std::vector<uint16_t> conf_cnt;
    std::vector<uint32_t> xor_conf;
    std::vector<int> active, active_pos;
    std::vector<int> free_list, free_pos;
    std::vector<int> tight1_list, tight1_pos;
    std::vector<int> tight2_list, tight2_pos;
    std::vector<uint32_t> pen;
    std::vector<int> tabu_until;

    QuotientDLS(const CayleyQuotient& q)
        : Q(q), N(q.N), in_set(N, 0), conf_cnt(N, 0), xor_conf(N, 0),
          active_pos(N, -1), free_pos(N, -1), tight1_pos(N, -1), tight2_pos(N, -1),
          pen(N, 0), tabu_until(N, 0) {}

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

    void reset() {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf_cnt.begin(), conf_cnt.end(), 0);
        std::fill(xor_conf.begin(), xor_conf.end(), 0);
        std::fill(active_pos.begin(), active_pos.end(), -1);
        std::fill(tight1_pos.begin(), tight1_pos.end(), -1);
        std::fill(tight2_pos.begin(), tight2_pos.end(), -1);
        std::fill(pen.begin(), pen.end(), 0);
        std::fill(tabu_until.begin(), tabu_until.end(), 0);
        active.clear(); tight1_list.clear(); tight2_list.clear();
        free_list.resize(N);
        for (int i = 0; i < N; ++i) { free_list[i] = i; free_pos[i] = i; }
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
        active[p] = last; active_pos[last] = p;
        active.pop_back(); active_pos[u] = -1;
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

    void fill_free(std::mt19937_64& rng, bool enforce_chiral) {
        while (!free_list.empty()) {
            int best_u = -1; uint32_t best_p = 0xFFFFFFFFU;
            int sz = (int)free_list.size();
            for (int s = 0; s < std::min(sz, 8); ++s) {
                int u = free_list[(sz <= 8) ? s : (int)(rng() % sz)];
                if (enforce_chiral && (Q.neg_vertex(u) == u || in_set[Q.neg_vertex(u)])) continue;
                if (pen[u] < best_p) { best_p = pen[u]; best_u = u; }
            }
            if (best_u == -1) {
                bool found = false;
                for (int u : free_list) {
                    if (Q.neg_vertex(u) != u && !in_set[Q.neg_vertex(u)]) { add_vertex(u); found = true; break; }
                }
                if (!found) break;
            } else {
                add_vertex(best_u);
            }
        }
    }

    bool force_insert_tight2(int y, int step, bool enforce_chiral) {
        if (enforce_chiral && (Q.neg_vertex(y) == y || in_set[Q.neg_vertex(y)])) return false;
        int b1 = -1, b2 = -1;
        Q.for_closed_nbrs(y, [&](int v) {
            if (in_set[v]) { if (b1 == -1) b1 = v; else b2 = v; }
        });
        if (b1 == -1 || b2 == -1) return false;
        rem_vertex(b1); rem_vertex(b2);
        tabu_until[b1] = step + 7; tabu_until[b2] = step + 7;
        add_vertex(y);
        return true;
    }

    // Solve starting from optional warm-start set `init`!
    std::vector<int> solve(const std::vector<int>& init, uint64_t seed, int max_steps, bool enforce_chiral) {
        std::mt19937_64 rng(seed);
        reset();
        for (int u : init) {
            if (conf_cnt[u] == 0) {
                if (!enforce_chiral || (Q.neg_vertex(u) != u && !in_set[Q.neg_vertex(u)]))
                    add_vertex(u);
            }
        }
        fill_free(rng, enforce_chiral);
        std::vector<int> best = active;
        int plateau = 0, pen_delay = 0;

        for (int step = 1; step <= max_steps; ++step) {
            bool imp = false;
            if (!tight1_list.empty()) {
                int ntry = std::min((int)tight1_list.size(), 24);
                for (int t = 0; t < ntry; ++t) {
                    int y = tight1_list[rng() % tight1_list.size()];
                    if (enforce_chiral && (Q.neg_vertex(y) == y || in_set[Q.neg_vertex(y)])) continue;
                    int x = (int)xor_conf[y];
                    int z_found = -1;
                    Q.for_closed_nbrs(x, [&](int z) {
                        if (z_found == -1 && z != y && z != x && conf_cnt[z] == 1 && !Q.is_closed_adj(y, z)) {
                            if (!enforce_chiral || (Q.neg_vertex(z) != z && !in_set[Q.neg_vertex(z)] && Q.neg_vertex(z) != y))
                                z_found = z;
                        }
                    });
                    if (z_found != -1) {
                        rem_vertex(x); add_vertex(y); add_vertex(z_found);
                        fill_free(rng, enforce_chiral);
                        imp = true; plateau = 0;
                        if (active.size() > best.size()) best = active;
                        break;
                    }
                }
            }
            if (imp) continue;

            if (plateau < 14 && !tight1_list.empty()) {
                int best_y = -1; uint32_t best_p = 0xFFFFFFFFU;
                int sz = (int)tight1_list.size();
                for (int s = 0; s < std::min(sz, 32); ++s) {
                    int y = tight1_list[rng() % sz];
                    if (tabu_until[y] > step) continue;
                    if (enforce_chiral && (Q.neg_vertex(y) == y || in_set[Q.neg_vertex(y)])) continue;
                    if (pen[y] < best_p) { best_p = pen[y]; best_y = y; }
                }
                if (best_y != -1) {
                    int x = (int)xor_conf[best_y];
                    rem_vertex(x);
                    tabu_until[x] = step + 5 + (int)(rng() % 5);
                    add_vertex(best_y);
                    fill_free(rng, enforce_chiral);
                    ++plateau;
                    if (active.size() > best.size()) { best = active; plateau = 0; }
                    continue;
                }
            }

            for (int x : active) pen[x]++;
            if (++pen_delay >= 40) { pen_delay = 0; for (int i = 0; i < N; ++i) pen[i] >>= 1; }
            plateau = 0;

            if (!tight2_list.empty() && (rng() % 10 < 8)) {
                int best_y = -1; uint32_t best_p = 0xFFFFFFFFU;
                int sz = (int)tight2_list.size();
                for (int s = 0; s < std::min(sz, 32); ++s) {
                    int y = tight2_list[rng() % sz];
                    if (tabu_until[y] > step) continue;
                    if (pen[y] < best_p) { best_p = pen[y]; best_y = y; }
                }
                if (best_y != -1 && force_insert_tight2(best_y, step, enforce_chiral)) {
                    fill_free(rng, enforce_chiral);
                    if (active.size() > best.size()) best = active;
                    continue;
                }
            }
            int k_drop = std::min((int)active.size(), 2 + (int)(rng() % 3));
            for (int d = 0; d < k_drop; ++d) {
                int x = active[rng() % active.size()];
                rem_vertex(x); tabu_until[x] = step + 4;
            }
            fill_free(rng, enforce_chiral);
            if (active.size() > best.size()) best = active;
        }
        return best;
    }
};

// Verify exact independent set and chirality on coordinate array (works for ANY D <= 8!)
bool verify_coords(int D, const std::vector<std::array<uint8_t, 8>>& pts, int& chiral_ov) {
    int m = (int)pts.size();
    // Sort/dedup check via 64-bit packed key
    std::vector<uint64_t> keys(m);
    for (int i = 0; i < m; ++i) {
        uint64_t k = 0;
        for (int j = 0; j < D; ++j) k = k * 7 + pts[i][j];
        keys[i] = k;
    }
    std::vector<uint64_t> sk = keys;
    std::sort(sk.begin(), sk.end());
    for (int i = 1; i < m; ++i) if (sk[i] == sk[i - 1]) return false;

    chiral_ov = 0;
    for (int i = 0; i < m; ++i) {
        uint64_t nk = 0;
        for (int j = 0; j < D; ++j) {
            int c = pts[i][j];
            nk = nk * 7 + (c == 0 ? 0 : (7 - c));
        }
        if (std::binary_search(sk.begin(), sk.end(), nk)) ++chiral_ov;
    }
    // Pairwise conflict check (parallelized for large m!)
    bool ok = true;
    #pragma omp parallel for schedule(dynamic, 64) reduction(&&:ok)
    for (int i = 0; i < m; ++i) {
        if (!ok) continue;
        for (int k = i + 1; k < m; ++k) {
            bool conf = true;
            for (int j = 0; j < D; ++j) {
                int d = std::abs((int)pts[i][j] - (int)pts[k][j]);
                if (d > 3) d = 7 - d;
                if (d >= 2) { conf = false; break; }
            }
            if (conf) { ok = false; break; }
        }
    }
    return ok;
}

void save_coords_json(const std::string& path, int D, const std::vector<std::array<uint8_t, 8>>& pts,
                      const std::string& meta, int chiral_ov) {
    std::ofstream out(path);
    out << "{\n  \"d\": " << D << ",\n  \"size\": " << pts.size()
        << ",\n  \"chiral_overlap\": " << chiral_ov
        << ",\n  \"meta\": \"" << meta << "\",\n  \"vertices\": [\n";
    for (size_t i = 0; i < pts.size(); ++i) {
        out << "    [";
        for (int j = 0; j < D; ++j) out << (int)pts[i][j] << (j + 1 < D ? "," : "");
        out << "]" << (i + 1 < pts.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
}

struct CandSubspace {
    std::vector<std::vector<int>> basis;
    int deg;
    int q_best;
    std::vector<int> q_sol;
};

void run_d6_ladder(const std::string& dir) {
    printf("\n================================================================\n");
    printf("STAGE A: d=6 SUBGROUP-DESCENT LADDER (|H|=49 -> |H|=7 -> Full)\n");
    printf("================================================================\n");
    fflush(stdout);

    // 1. Generate 200 diverse full-support edge-free 2D subspaces in F_7^6
    std::mt19937_64 rng(60606);
    std::vector<std::vector<std::vector<int>>> bases;
    for (int tries = 0; tries < 20000 && (int)bases.size() < 160; ++tries) {
        std::vector<int> v1(6), v2(6);
        for (int j = 0; j < 6; ++j) {
            if (tries % 3 == 0) {
                static constexpr int touch[5] = {0, 1, 2, 5, 6};
                v1[j] = touch[rng() % 5]; v2[j] = touch[rng() % 5];
            } else {
                v1[j] = (int)(rng() % 7); v2[j] = (int)(rng() % 7);
            }
        }
        CayleyQuotient Q;
        if (!Q.build(6, {v1, v2}, true)) continue;
        if (Q.closed_deg - 1 > 650) continue;
        bases.push_back(Q.H_basis);
    }
    printf("Generated %zu dense full-support 2D subspaces (deg <= 650). Scanning fast...\n", bases.size());
    fflush(stdout);

    std::vector<CandSubspace> cands(bases.size());
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t idx = 0; idx < bases.size(); ++idx) {
        CayleyQuotient Q;
        Q.build(6, bases[idx], true);
        std::vector<int> best_s;
        for (int r = 0; r < 6; ++r) {
            QuotientDLS solver(Q);
            auto s = solver.solve({}, 10007ULL * idx + 997ULL * r + 1, 15000, false);
            if (s.size() > best_s.size()) best_s = std::move(s);
        }
        cands[idx] = {bases[idx], Q.closed_deg - 1, (int)best_s.size(), std::move(best_s)};
    }

    std::sort(cands.begin(), cands.end(), [](const CandSubspace& a, const CandSubspace& b) {
        if (a.q_best != b.q_best) return a.q_best > b.q_best;
        return a.deg < b.deg;
    });

    int n22 = 0, n23 = 0;
    for (auto& c : cands) { if (c.q_best >= 22) ++n22; if (c.q_best >= 23) ++n23; }
    printf("d=6 2D scan done: max q_best=%d (lifted=%d), count>=22: %d, count>=23: %d\n",
           cands[0].q_best, cands[0].q_best * 49, n22, n23);
    for (int i = 0; i < std::min(8, (int)cands.size()); ++i) {
        printf("  top#%d: q_best=%d (lift=%d) deg=%d basis=[[%d,%d,%d,%d,%d,%d],[%d,%d,%d,%d,%d,%d]]\n",
               i, cands[i].q_best, cands[i].q_best * 49, cands[i].deg,
               cands[i].basis[0][0], cands[i].basis[0][1], cands[i].basis[0][2],
               cands[i].basis[0][3], cands[i].basis[0][4], cands[i].basis[0][5],
               cands[i].basis[1][0], cands[i].basis[1][1], cands[i].basis[1][2],
               cands[i].basis[1][3], cands[i].basis[1][4], cands[i].basis[1][5]);
    }
    fflush(stdout);

    // 2. Subgroup-Descent Ladder: |H|=49 -> ALL 8 intermediate 1D subgroups |H|=7 (|Q|=16,807)!!
    printf("\nDescending top 4 subspaces from |H|=49 -> intermediate |H|=7 (|Q|=16,807)...\n");
    fflush(stdout);
    int best_d6_lifted = 0;
    std::vector<std::array<uint8_t, 8>> best_d6_pts;
    std::string best_d6_meta;
    int best_d6_ch = -1;

    for (int ci = 0; ci < std::min(4, (int)cands.size()); ++ci) {
        CayleyQuotient Q2;
        Q2.build(6, cands[ci].basis, true);
        // Generate all 8 1D subgroups of H_2: v1, and v2 + t*v1 for t=0..6
        std::vector<std::vector<int>> sub1_vecs;
        sub1_vecs.push_back(cands[ci].basis[0]);
        for (int t = 0; t < 7; ++t) {
            std::vector<int> v(6);
            for (int j = 0; j < 6; ++j) v[j] = (cands[ci].basis[1][j] + t * cands[ci].basis[0][j]) % 7;
            sub1_vecs.push_back(v);
        }
        #pragma omp parallel for schedule(dynamic, 1)
        for (int si = 0; si < 8; ++si) {
            CayleyQuotient Q1;
            if (!Q1.build(6, {sub1_vecs[si]}, false)) continue;
            auto warm = Q2.lift_to_finer(cands[ci].q_sol, Q1);
            std::vector<int> best1 = warm;
            for (int r = 0; r < 3; ++r) {
                QuotientDLS solver(Q1);
                auto s = solver.solve(warm, 88888ULL * ci + 999ULL * si + r, 25000, false);
                if (s.size() > best1.size()) best1 = std::move(s);
            }
            int lifted_sz = (int)best1.size() * 7;
            #pragma omp critical
            {
                printf("  [cand#%d -> 1D sub#%d (deg=%d)] warm=%zu (%zu) -> best1=%zu (lift=%d, r=%.6f)\n",
                       ci, si, Q1.closed_deg - 1, warm.size(), warm.size() * 7,
                       best1.size(), lifted_sz, std::pow((double)lifted_sz, 1.0 / 6.0));
                fflush(stdout);
                if (lifted_sz > best_d6_lifted) {
                    auto pts = Q1.lift_coords(best1);
                    int ch = -1;
                    if (verify_coords(6, pts, ch)) {
                        best_d6_lifted = lifted_sz;
                        best_d6_pts = std::move(pts);
                        best_d6_ch = ch;
                        best_d6_meta = "d6_ladder_49_to_7_c" + std::to_string(ci) + "_s" + std::to_string(si);
                    }
                }
            }
        }
    }
    if (best_d6_lifted >= 1078) {
        save_coords_json(dir + "d6_ladder_best.json", 6, best_d6_pts, best_d6_meta, best_d6_ch);
        printf(">>> SAVED d=6 ladder best: size=%d (rate=%.6f, |S∩-S|=%d)\n",
               best_d6_lifted, std::pow((double)best_d6_lifted, 1.0 / 6.0), best_d6_ch);
        fflush(stdout);
    }
}

void run_d7_ladder(const std::string& dir) {
    printf("\n================================================================\n");
    printf("STAGE B: d=7 SUBGROUP-DESCENT LADDER (|H|=343 -> |H|=49 -> |H|=7)\n");
    printf("================================================================\n");
    fflush(stdout);

    // 1. Generate 120 dense full-support edge-free 3D subspaces ([7,3]_7 codes, |H|=343, |Q|=2,401)!
    std::mt19937_64 rng(707070);
    std::vector<std::vector<std::vector<int>>> bases;
    for (int tries = 0; tries < 80000 && (int)bases.size() < 120; ++tries) {
        std::vector<std::vector<int>> B(3, std::vector<int>(7));
        for (int r = 0; r < 3; ++r)
            for (int j = 0; j < 7; ++j)
                B[r][j] = (int)(rng() % 7);
        CayleyQuotient Q;
        if (!Q.build(7, B, true)) continue;
        bases.push_back(Q.H_basis);
    }
    printf("Generated %zu valid full-support [7,3]_7 codes (|H|=343, |Q|=2,401). Scanning...\n", bases.size());
    fflush(stdout);

    std::vector<CandSubspace> cands(bases.size());
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t idx = 0; idx < bases.size(); ++idx) {
        CayleyQuotient Q;
        Q.build(7, bases[idx], true);
        std::vector<int> best_s;
        for (int r = 0; r < 8; ++r) {
            QuotientDLS solver(Q);
            auto s = solver.solve({}, 77777ULL * idx + 997ULL * r + 1, 15000, false);
            if (s.size() > best_s.size()) best_s = std::move(s);
        }
        cands[idx] = {bases[idx], Q.closed_deg - 1, (int)best_s.size(), std::move(best_s)};
    }

    std::sort(cands.begin(), cands.end(), [](const CandSubspace& a, const CandSubspace& b) {
        if (a.q_best != b.q_best) return a.q_best > b.q_best;
        return a.deg < b.deg;
    });

    printf("d=7 [7,3]_7 scan done: max q_best=%d (lifted=%d, rate=%.6f)\n",
           cands[0].q_best, cands[0].q_best * 343, std::pow((double)(cands[0].q_best * 343), 1.0 / 7.0));
    for (int i = 0; i < std::min(10, (int)cands.size()); ++i) {
        printf("  top#%d: q_best=%2d (lift=%4d) deg=%4d\n",
               i, cands[i].q_best, cands[i].q_best * 343, cands[i].deg);
    }
    fflush(stdout);

    // 2. Descend top 4 [7,3]_7 codes from |H|=343 -> 2D subspaces |H|=49 (|Q|=16,807)!!
    // Both CHIRAL (|S cap -S| = 0) and GENERAL!
    printf("\nDescending top 4 [7,3]_7 codes from |H|=343 -> |H|=49 (|Q|=16,807)...\n");
    fflush(stdout);
    int best_d7_gen = 0, best_d7_chiral = 0;
    std::vector<std::array<uint8_t, 8>> best_d7_gen_pts, best_d7_ch_pts;
    std::string best_d7_gen_meta, best_d7_ch_meta;
    int best_d7_gen_ch = -1;

    for (int ci = 0; ci < std::min(4, (int)cands.size()); ++ci) {
        CayleyQuotient Q3;
        Q3.build(7, cands[ci].basis, true);
        // Pick 6 distinct 2D subspaces of H_3 (drop row 0, drop row 1, drop row 2, and combinations)
        std::vector<std::vector<std::vector<int>>> sub2_list;
        auto add_comb = [&](int a0, int a1, int a2, int b0, int b1, int b2) {
            std::vector<int> u(7, 0), v(7, 0);
            for (int j = 0; j < 7; ++j) {
                u[j] = (a0 * cands[ci].basis[0][j] + a1 * cands[ci].basis[1][j] + a2 * cands[ci].basis[2][j]) % 7;
                v[j] = (b0 * cands[ci].basis[0][j] + b1 * cands[ci].basis[1][j] + b2 * cands[ci].basis[2][j]) % 7;
            }
            sub2_list.push_back({u, v});
        };
        add_comb(1,0,0, 0,1,0);
        add_comb(1,0,0, 0,0,1);
        add_comb(0,1,0, 0,0,1);
        add_comb(1,1,0, 0,0,1);
        add_comb(1,0,1, 0,1,0);
        add_comb(1,1,1, 0,1,2);

        #pragma omp parallel for schedule(dynamic, 1)
        for (int si = 0; si < (int)sub2_list.size(); ++si) {
            CayleyQuotient Q2;
            if (!Q2.build(7, sub2_list[si], false)) continue;
            auto warm = Q3.lift_to_finer(cands[ci].q_sol, Q2);

            for (int ch_mode = 0; ch_mode < 2; ++ch_mode) {
                bool enforce_ch = (ch_mode == 1);
                // If enforcing chiral, shift warm by a nonzero vector if 0 in warm so |S cap -S| = 0!
                std::vector<int> seed_w = warm;
                if (enforce_ch) {
                    // Try a random shift in Q2 so warm has zero overlap with -warm!
                    for (int sh = 0; sh < Q2.N; ++sh) {
                        std::vector<int> shifted;
                        shifted.reserve(warm.size());
                        std::vector<uint8_t> mark(Q2.N, 0);
                        bool ok_ch = true;
                        for (int u : warm) {
                            // add sh mod 7
                            int id = 0;
                            for (int k = 0; k < Q2.K; ++k) {
                                int ck = (Q2.coords[u][k] + Q2.coords[sh][k]) % 7;
                                id += ck * Q2.p7[k];
                            }
                            if (id == 0) { ok_ch = false; break; }
                            mark[id] = 1;
                            shifted.push_back(id);
                        }
                        if (!ok_ch) continue;
                        for (int id : shifted) {
                            if (mark[Q2.neg_vertex(id)]) { ok_ch = false; break; }
                        }
                        if (ok_ch) { seed_w = std::move(shifted); break; }
                    }
                }
                std::vector<int> best2 = seed_w;
                for (int r = 0; r < 2; ++r) {
                    QuotientDLS solver(Q2);
                    auto s = solver.solve(seed_w, 55555ULL * ci + 997ULL * si + 13ULL * r + ch_mode, 20000, enforce_ch);
                    if (s.size() > best2.size()) best2 = std::move(s);
                }
                int lifted_sz = (int)best2.size() * 49;
                auto pts = Q2.lift_coords(best2);
                int ch = -1;
                bool ok = verify_coords(7, pts, ch);
                #pragma omp critical
                {
                    printf("  [d7 cand#%d -> 2D sub#%d (ch_mode=%d, deg=%d)] warm=%zu -> best2=%zu (lift=%d, r=%.6f, ok=%d, |S∩-S|=%d)\n",
                           ci, si, ch_mode, Q2.closed_deg - 1, seed_w.size(), best2.size(), lifted_sz,
                           std::pow((double)lifted_sz, 1.0 / 7.0), (int)ok, ch);
                    fflush(stdout);
                    if (ok && lifted_sz > best_d7_gen) {
                        best_d7_gen = lifted_sz; best_d7_gen_pts = pts; best_d7_gen_ch = ch;
                        best_d7_gen_meta = "d7_ladder_343_to_49_c" + std::to_string(ci) + "_s" + std::to_string(si);
                    }
                    if (ok && ch == 0 && lifted_sz > best_d7_chiral) {
                        best_d7_chiral = lifted_sz; best_d7_ch_pts = pts;
                        best_d7_ch_meta = "d7_ladder_chiral_343_to_49_c" + std::to_string(ci) + "_s" + std::to_string(si);
                    }
                }
            }
        }
    }
    if (best_d7_chiral >= 3400) {
        save_coords_json(dir + "d7_ladder_chiral_best.json", 7, best_d7_ch_pts, best_d7_ch_meta, 0);
        printf(">>> SAVED d=7 CHIRAL ladder best: size=%d (rate=%.6f, |S∩-S|=0)\n",
               best_d7_chiral, std::pow((double)best_d7_chiral, 1.0 / 7.0));
    }
    if (best_d7_gen >= 3500) {
        save_coords_json(dir + "d7_ladder_gen_best.json", 7, best_d7_gen_pts, best_d7_gen_meta, best_d7_gen_ch);
        printf(">>> SAVED d=7 GENERAL ladder best: size=%d (rate=%.6f, |S∩-S|=%d)\n",
               best_d7_gen, std::pow((double)best_d7_gen, 1.0 / 7.0), best_d7_gen_ch);
    }
    fflush(stdout);
}

void run_d8_ladder(const std::string& dir) {
    printf("\n================================================================\n");
    printf("STAGE C: d=8 SUBGROUP-DESCENT LADDER (|H|=2401 -> |H|=343)\n");
    printf("================================================================\n");
    fflush(stdout);

    // Generate valid [8, 4]_7 codes (|H|=2,401, |Q|=2,401)
    // To find valid [8, 4]_7 quickly, pick systematic [I_4 | P] and check edge-freeness!
    std::mt19937_64 rng(808080);
    std::vector<std::vector<std::vector<int>>> bases;
    for (int tries = 0; tries < 40000 && (int)bases.size() < 40; ++tries) {
        std::vector<std::vector<int>> B(4, std::vector<int>(8, 0));
        for (int r = 0; r < 4; ++r) {
            B[r][r] = 1;
            for (int c = 4; c < 8; ++c) B[r][c] = (int)(rng() % 7);
        }
        CayleyQuotient Q;
        if (!Q.build(8, B, true)) continue;
        bases.push_back(Q.H_basis);
    }
    printf("Generated %zu valid full-support [8,4]_7 codes (|H|=2401, |Q|=2401). Scanning...\n", bases.size());
    fflush(stdout);
    if (bases.empty()) return;

    std::vector<CandSubspace> cands(bases.size());
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t idx = 0; idx < bases.size(); ++idx) {
        CayleyQuotient Q;
        Q.build(8, bases[idx], true);
        std::vector<int> best_s;
        for (int r = 0; r < 6; ++r) {
            QuotientDLS solver(Q);
            auto s = solver.solve({}, 88888ULL * idx + 997ULL * r + 1, 10000, false);
            if (s.size() > best_s.size()) best_s = std::move(s);
        }
        cands[idx] = {bases[idx], Q.closed_deg - 1, (int)best_s.size(), std::move(best_s)};
    }
    std::sort(cands.begin(), cands.end(), [](const CandSubspace& a, const CandSubspace& b) {
        if (a.q_best != b.q_best) return a.q_best > b.q_best;
        return a.deg < b.deg;
    });
    printf("d=8 [8,4]_7 scan done: max q_best=%d (lift=%d, rate=%.6f)\n",
           cands[0].q_best, cands[0].q_best * 2401, std::pow((double)(cands[0].q_best * 2401), 1.0 / 8.0));
    for (int i = 0; i < std::min(6, (int)cands.size()); ++i) {
        printf("  top#%d: q_best=%d (lift=%d) deg=%d\n", i, cands[i].q_best, cands[i].q_best * 2401, cands[i].deg);
    }
    fflush(stdout);

    // Descend top 3 from |H|=2401 -> 3D subspaces |H|=343 (|Q|=16,807)!
    int best_d8 = 0;
    std::vector<std::array<uint8_t, 8>> best_d8_pts;
    std::string best_d8_meta;
    int best_d8_ch = -1;

    for (int ci = 0; ci < std::min(3, (int)cands.size()); ++ci) {
        CayleyQuotient Q4;
        Q4.build(8, cands[ci].basis, true);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int drop = 0; drop < 4; ++drop) {
            std::vector<std::vector<int>> sub3;
            for (int r = 0; r < 4; ++r) if (r != drop) sub3.push_back(cands[ci].basis[r]);
            CayleyQuotient Q3;
            if (!Q3.build(8, sub3, false)) continue;
            auto warm = Q4.lift_to_finer(cands[ci].q_sol, Q3);
            std::vector<int> best3 = warm;
            for (int r = 0; r < 2; ++r) {
                QuotientDLS solver(Q3);
                auto s = solver.solve(warm, 99991ULL * ci + 997ULL * drop + r, 15000, false);
                if (s.size() > best3.size()) best3 = std::move(s);
            }
            int lifted_sz = (int)best3.size() * 343;
            #pragma omp critical
            {
                printf("  [d8 cand#%d -> 3D drop#%d (deg=%d)] warm=%zu (%zu) -> best3=%zu (lift=%d, r=%.6f)\n",
                       ci, drop, Q3.closed_deg - 1, warm.size(), warm.size() * 343,
                       best3.size(), lifted_sz, std::pow((double)lifted_sz, 1.0 / 8.0));
                fflush(stdout);
                if (lifted_sz > best_d8) {
                    auto pts = Q3.lift_coords(best3);
                    int ch = -1;
                    if (verify_coords(8, pts, ch)) {
                        best_d8 = lifted_sz; best_d8_pts = std::move(pts); best_d8_ch = ch;
                        best_d8_meta = "d8_ladder_2401_to_343_c" + std::to_string(ci) + "_d" + std::to_string(drop);
                    }
                }
            }
        }
    }
    if (best_d8 >= 12000) {
        save_coords_json(dir + "d8_ladder_best.json", 8, best_d8_pts, best_d8_meta, best_d8_ch);
        printf(">>> SAVED d=8 ladder best: size=%d (rate=%.6f, |S∩-S|=%d)\n",
               best_d8, std::pow((double)best_d8, 1.0 / 8.0), best_d8_ch);
    }
    fflush(stdout);
}

int main(int argc, char** argv) {
    int stage = (argc > 1) ? std::atoi(argv[1]) : 0;
    std::string dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/";
    if (stage == 6 || stage == 0) run_d6_ladder(dir);
    if (stage == 7 || stage == 0) run_d7_ladder(dir);
    if (stage == 8 || stage == 0) run_d8_ladder(dir);
    return 0;
}
