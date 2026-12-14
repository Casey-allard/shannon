// Stage 41 Move 2 - WP 2.2:
// Coordinate-Monomial Quotient Cold-Seed Generator + Full-Graph Symmetry-Breaking
// Unweighted Hard-Core Refinement Engine for C_q^{boxtimes d} (q in {5, 7}, d in {4..8}).
//
// Zero Z_q-translation quotients (deduped against Q_343, 3426/3430, Y_367 single boxes).
// Uses on-the-fly neighbor generation so even full d=8 (N=5,764,801) runs in <150 MB RAM!
// Compiled with: g++ -O3 -march=native -fopenmp -std=c++20 (binary deleted before close-out).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

struct GroupElem {
    int8_t perm[8];  // new_coord[j] = sign[j] * old_coord[perm[j]] mod q
    int8_t sign[8];
};

static std::vector<GroupElem> build_group(int d, const std::string& gname) {
    std::vector<GroupElem> gens;
    auto make_id = [&]() {
        GroupElem e;
        for (int j = 0; j < 8; ++j) { e.perm[j] = (int8_t)j; e.sign[j] = 1; }
        return e;
    };
    auto compose = [&](const GroupElem& a, const GroupElem& b) {
        // (a o b)(x)_j = a.sign[j] * b(x)_{a.perm[j]} = a.sign[j]*b.sign[a.perm[j]] * x_{b.perm[a.perm[j]]}
        GroupElem r = make_id();
        for (int j = 0; j < d; ++j) {
            r.perm[j] = b.perm[a.perm[j]];
            r.sign[j] = (int8_t)(a.sign[j] * b.sign[a.perm[j]]);
        }
        return r;
    };
    auto eq = [&](const GroupElem& a, const GroupElem& b) {
        for (int j = 0; j < d; ++j)
            if (a.perm[j] != b.perm[j] || a.sign[j] != b.sign[j]) return false;
        return true;
    };

    GroupElem rot = make_id();
    for (int j = 0; j < d; ++j) rot.perm[j] = (int8_t)((j + d - 1) % d);

    GroupElem neg = rot;
    neg.sign[0] = -1;

    GroupElem pm = make_id();
    for (int j = 0; j < d; ++j) pm.sign[j] = -1;

    GroupElem rev = make_id();
    for (int j = 0; j < d; ++j) rev.perm[j] = (int8_t)(d - 1 - j);

    if (gname == "rot") {
        gens.push_back(rot);
    } else if (gname == "neg") {
        gens.push_back(neg);
    } else if (gname == "rot_pm") {
        gens.push_back(rot);
        gens.push_back(pm);
    } else if (gname == "dih") {
        gens.push_back(rot);
        gens.push_back(rev);
    } else if (gname == "dih_pm") {
        gens.push_back(rot);
        gens.push_back(rev);
        gens.push_back(pm);
    } else if (gname == "neg_dih") {
        gens.push_back(neg);
        gens.push_back(rev);
    } else if (gname == "agl7" && d == 7) {
        // j -> (j + 1) mod 7 and j -> (2*j) mod 7 (order 21)
        gens.push_back(rot);
        GroupElem mul2 = make_id();
        for (int j = 0; j < 7; ++j) mul2.perm[j] = (int8_t)((2 * j) % 7);
        gens.push_back(mul2);
    } else if (gname == "agl7_pm" && d == 7) {
        gens.push_back(rot);
        GroupElem mul2 = make_id();
        for (int j = 0; j < 7; ++j) mul2.perm[j] = (int8_t)((2 * j) % 7);
        gens.push_back(mul2);
        gens.push_back(pm);
    } else if (gname == "agl7_full" && d == 7) {
        gens.push_back(rot);
        GroupElem mul3 = make_id();
        for (int j = 0; j < 7; ++j) mul3.perm[j] = (int8_t)((3 * j) % 7);
        gens.push_back(mul3);
    } else if (gname == "hyp8" && d == 8) {
        // F_2^3 translations + Z_3 cyclic bit rotation on indices 0..7 (order 24)
        for (int b = 0; b < 3; ++b) {
            GroupElem tr = make_id();
            for (int j = 0; j < 8; ++j) tr.perm[j] = (int8_t)(j ^ (1 << b));
            gens.push_back(tr);
        }
        GroupElem brot = make_id();
        for (int j = 0; j < 8; ++j) {
            int b0 = j & 1, b1 = (j >> 1) & 1, b2 = (j >> 2) & 1;
            brot.perm[j] = (int8_t)((b2) | (b0 << 1) | (b1 << 2));
        }
        gens.push_back(brot);
    } else if (gname == "hyp8_pm" && d == 8) {
        for (int b = 0; b < 3; ++b) {
            GroupElem tr = make_id();
            for (int j = 0; j < 8; ++j) tr.perm[j] = (int8_t)(j ^ (1 << b));
            gens.push_back(tr);
        }
        GroupElem brot = make_id();
        for (int j = 0; j < 8; ++j) {
            int b0 = j & 1, b1 = (j >> 1) & 1, b2 = (j >> 2) & 1;
            brot.perm[j] = (int8_t)((b2) | (b0 << 1) | (b1 << 2));
        }
        gens.push_back(brot);
        gens.push_back(pm);
    } else if (gname == "hyp8_gl7" && d == 8) {
        // F_2^3 translations + order-7 Singer cycle on F_2^3 (order 56!)
        for (int b = 0; b < 3; ++b) {
            GroupElem tr = make_id();
            for (int j = 0; j < 8; ++j) tr.perm[j] = (int8_t)(j ^ (1 << b));
            gens.push_back(tr);
        }
        // Linear map over F_2^3 with poly x^3 + x + 1: (b0,b1,b2) -> (b2, b0^b2, b1)
        GroupElem sing = make_id();
        for (int j = 0; j < 8; ++j) {
            int b0 = j & 1, b1 = (j >> 1) & 1, b2 = (j >> 2) & 1;
            sing.perm[j] = (int8_t)(b2 | ((b0 ^ b2) << 1) | (b1 << 2));
        }
        gens.push_back(sing);
    } else if (gname == "neg2_6" && d == 6) {
        // Block-3 cyclic + 2-block swap with sign flip (order 6 or 12)
        GroupElem g1 = make_id();
        int p1[6] = {1, 2, 0, 4, 5, 3};
        for (int j = 0; j < 6; ++j) g1.perm[j] = (int8_t)p1[j];
        GroupElem g2 = make_id();
        int p2[6] = {3, 4, 5, 0, 1, 2};
        for (int j = 0; j < 6; ++j) { g2.perm[j] = (int8_t)p2[j]; g2.sign[j] = (j < 3) ? -1 : 1; }
        gens.push_back(g1);
        gens.push_back(g2);
    } else {
        std::fprintf(stderr, "Unknown group '%s' for d=%d\n", gname.c_str(), d);
        std::exit(1);
    }

    // BFS closure
    std::vector<GroupElem> G;
    G.push_back(make_id());
    for (size_t i = 0; i < G.size(); ++i) {
        for (const auto& gen : gens) {
            GroupElem nxt = compose(gen, G[i]);
            bool found = false;
            for (const auto& old : G) {
                if (eq(old, nxt)) { found = true; break; }
            }
            if (!found) G.push_back(nxt);
        }
    }
    return G;
}

struct TorusMeta {
    int q, d, N, deg;
    int strides[8];
    int8_t deltas[6561][8]; // up to 3^8 = 6561

    void init(int q_, int d_) {
        q = q_; d = d_;
        N = 1; deg = 1;
        for (int j = 0; j < d; ++j) { N *= q; deg *= 3; }
        deg -= 1;
        int s = 1;
        for (int j = d - 1; j >= 0; --j) { strides[j] = s; s *= q; }
        int idx = 0;
        for (int m = 0; m < deg + 1; ++m) {
            int tmp = m;
            bool nz = false;
            int8_t dv[8] = {0};
            for (int j = d - 1; j >= 0; --j) {
                int r = tmp % 3; tmp /= 3;
                dv[j] = (int8_t)(r - 1);
                if (dv[j] != 0) nz = true;
            }
            if (nz) {
                std::memcpy(deltas[idx++], dv, 8);
            }
        }
    }

    inline void decode(int v, int8_t c[8]) const {
        for (int j = d - 1; j >= 0; --j) {
            c[j] = (int8_t)(v % q);
            v /= q;
        }
    }

    inline int encode(const int8_t c[8]) const {
        int v = 0;
        for (int j = 0; j < d; ++j) v += c[j] * strides[j];
        return v;
    }

    inline int apply_elem(int v, const GroupElem& g) const {
        int8_t c[8], nc[8];
        decode(v, c);
        for (int j = 0; j < d; ++j) {
            int val = (int)g.sign[j] * (int)c[g.perm[j]];
            if (val < 0) val += q;
            nc[j] = (int8_t)val;
        }
        return encode(nc);
    }

    inline bool is_adj_coords(const int8_t a[8], const int8_t b[8]) const {
        bool same = true;
        for (int j = 0; j < d; ++j) {
            int df = std::abs((int)a[j] - (int)b[j]);
            if (df != 0) same = false;
            if (df > 1 && df < q - 1) return false;
        }
        return !same;
    }

    inline bool is_adj_verts(int u, int v) const {
        if (u == v) return true;
        int8_t a[8], b[8];
        decode(u, a);
        decode(v, b);
        for (int j = 0; j < d; ++j) {
            int df = std::abs((int)a[j] - (int)b[j]);
            if (df > 1 && df < q - 1) return false;
        }
        return true;
    }

    // Fast neighbor generator into buffer out[deg]
    inline void get_neighbors(int v, int32_t* out) const {
        int8_t c[8];
        decode(v, c);
        // Precompute shifted coordinates per axis: c[j]-1, c[j], c[j]+1 mod q times stride[j]
        int tab[8][3];
        for (int j = 0; j < d; ++j) {
            int cm = (c[j] == 0) ? (q - 1) : (c[j] - 1);
            int cp = (c[j] == q - 1) ? 0 : (c[j] + 1);
            tab[j][0] = cm * strides[j];
            tab[j][1] = c[j] * strides[j];
            tab[j][2] = cp * strides[j];
        }
        // Iterative nested loop via precomputed deltas? Even faster: recursive/flat unrolled!
        // Build recursively over axes:
        int cur = 1;
        out[0] = 0;
        // Wait: out has size deg, we need deg+1 temporarily, so skip v at end!
        // Actually use a small local buffer of size <= 6561!
        int32_t tmp[6561];
        tmp[0] = 0;
        for (int j = 0; j < d; ++j) {
            int t0 = tab[j][0], t1 = tab[j][1], t2 = tab[j][2];
            for (int i = cur - 1; i >= 0; --i) {
                int base = tmp[i];
                tmp[3 * i + 0] = base + t0;
                tmp[3 * i + 1] = base + t1;
                tmp[3 * i + 2] = base + t2;
            }
            cur *= 3;
        }
        int mid = cur / 2; // exact index of (0,0,...,0) delta!
        std::memcpy(out, tmp, (size_t)mid * sizeof(int32_t));
        std::memcpy(out + mid, tmp + mid + 1, (size_t)(cur - mid - 1) * sizeof(int32_t));
    }
};

struct QuotientGraph {
    int n_orbits = 0;
    int n_total_orbits = 0;
    int group_order = 0;
    std::vector<int> rep;             // representative vertex in C_q^d for valid orbit u
    std::vector<int> weight;          // |O_u|
    std::vector<int32_t> orbit_of_v;  // -1 if vertex belongs to self-conflicting orbit
    std::vector<size_t> adj_ptr;
    std::vector<int32_t> adj_idx;
};

static QuotientGraph build_quotient(const TorusMeta& T, const std::vector<GroupElem>& G) {
    QuotientGraph Q;
    Q.group_order = (int)G.size();
    Q.orbit_of_v.assign(T.N, -2); // -2 = unvisited, -1 = invalid (self-conflicting)

    std::vector<int> orb;
    orb.reserve(G.size());
    std::vector<std::array<int8_t, 8>> orb_coords;
    orb_coords.reserve(G.size());

    for (int v = 0; v < T.N; ++v) {
        if (Q.orbit_of_v[v] != -2) continue;
        Q.n_total_orbits++;
        orb.clear();
        for (const auto& g : G) {
            int u = T.apply_elem(v, g);
            if (Q.orbit_of_v[u] == -2) {
                Q.orbit_of_v[u] = -3; // temp mark
                orb.push_back(u);
            }
        }
        // Check self-independence: representative v vs all other u in orb (by G-transitivity!)
        int8_t cv[8], cu[8];
        T.decode(v, cv);
        bool self_ok = true;
        for (size_t i = 1; i < orb.size(); ++i) {
            T.decode(orb[i], cu);
            if (T.is_adj_coords(cv, cu)) {
                self_ok = false;
                break;
            }
        }
        if (self_ok) {
            int oid = Q.n_orbits++;
            Q.rep.push_back(v);
            Q.weight.push_back((int)orb.size());
            for (int u : orb) Q.orbit_of_v[u] = oid;
        } else {
            for (int u : orb) Q.orbit_of_v[u] = -1;
        }
    }

    // Build CSR adjacency of valid orbits (parallelized across threads <= 5)
    std::vector<std::vector<int32_t>> rows(Q.n_orbits);
    #pragma omp parallel
    {
        std::vector<int32_t> nbs(T.deg);
        std::vector<int32_t> row_buf;
        row_buf.reserve(T.deg);
        #pragma omp for schedule(dynamic, 256)
        for (int oid = 0; oid < Q.n_orbits; ++oid) {
            T.get_neighbors(Q.rep[oid], nbs.data());
            row_buf.clear();
            for (int m = 0; m < T.deg; ++m) {
                int noid = Q.orbit_of_v[nbs[m]];
                if (noid >= 0 && noid != oid) row_buf.push_back(noid);
            }
            std::sort(row_buf.begin(), row_buf.end());
            row_buf.erase(std::unique(row_buf.begin(), row_buf.end()), row_buf.end());
            rows[oid] = row_buf;
        }
    }

    Q.adj_ptr.resize(Q.n_orbits + 1, 0);
    for (int i = 0; i < Q.n_orbits; ++i) Q.adj_ptr[i + 1] = Q.adj_ptr[i] + rows[i].size();
    Q.adj_idx.resize(Q.adj_ptr[Q.n_orbits]);
    for (int i = 0; i < Q.n_orbits; ++i) {
        if (!rows[i].empty())
            std::memcpy(&Q.adj_idx[Q.adj_ptr[i]], rows[i].data(), rows[i].size() * sizeof(int32_t));
    }
    return Q;
}

// Weighted MWIS cold-seed search on QuotientGraph Q
static std::pair<int, std::vector<int>> solve_quotient_mwis(
    const QuotientGraph& Q, int seed, double time_ms, int ruin_pct) {
    auto t0 = std::chrono::steady_clock::now();
    std::mt19937_64 rng((uint64_t)seed * 2862933555777941757ULL + 3037000493ULL);
    int M = Q.n_orbits;
    if (M == 0) return {0, {}};

    std::vector<uint8_t> in_set(M, 0);
    std::vector<uint32_t> conf(M, 0);
    std::vector<int> members;
    members.reserve(M / 8);
    std::vector<int> mem_pos(M, -1);
    int cur_w = 0;

    std::vector<int> avail;
    avail.reserve(M);
    std::vector<int> avail_pos(M, -1);
    for (int i = 0; i < M; ++i) { avail.push_back(i); avail_pos[i] = i; }

    auto avail_add = [&](int u) {
        if (avail_pos[u] == -1 && !in_set[u] && conf[u] == 0) {
            avail_pos[u] = (int)avail.size();
            avail.push_back(u);
        }
    };
    auto avail_rem = [&](int u) {
        int p = avail_pos[u];
        if (p != -1) {
            int last = avail.back();
            avail[p] = last; avail_pos[last] = p;
            avail.pop_back(); avail_pos[u] = -1;
        }
    };
    auto add_orb = [&](int u) {
        in_set[u] = 1;
        avail_rem(u);
        mem_pos[u] = (int)members.size();
        members.push_back(u);
        cur_w += Q.weight[u];
        size_t s = Q.adj_ptr[u], e = Q.adj_ptr[u + 1];
        for (size_t i = s; i < e; ++i) {
            int v = Q.adj_idx[i];
            if (conf[v] == 0) avail_rem(v);
            conf[v]++;
        }
    };
    auto rem_orb = [&](int u) {
        in_set[u] = 0;
        int p = mem_pos[u];
        int last = members.back();
        members[p] = last; mem_pos[last] = p;
        members.pop_back(); mem_pos[u] = -1;
        cur_w -= Q.weight[u];
        size_t s = Q.adj_ptr[u], e = Q.adj_ptr[u + 1];
        for (size_t i = s; i < e; ++i) {
            int v = Q.adj_idx[i];
            conf[v]--;
            if (conf[v] == 0 && !in_set[v]) avail_add(v);
        }
        avail_add(u);
    };

    auto greedy_fill = [&]() {
        while (!avail.empty()) {
            // Bias slightly toward larger weight / lower degree orbits (sample up to 8)
            int best_u = avail[rng() % avail.size()];
            double best_sc = (double)Q.weight[best_u] / (1.0 + 0.01 * (double)(Q.adj_ptr[best_u + 1] - Q.adj_ptr[best_u]));
            int ns = std::min((int)avail.size(), 6);
            for (int k = 1; k < ns; ++k) {
                int u = avail[rng() % avail.size()];
                double sc = (double)Q.weight[u] / (1.0 + 0.01 * (double)(Q.adj_ptr[u + 1] - Q.adj_ptr[u]));
                if (sc > best_sc) { best_sc = sc; best_u = u; }
            }
            add_orb(best_u);
        }
    };

    auto is_q_adj = [&](int u, int v) -> bool {
        if (u == v) return true;
        auto b = Q.adj_idx.begin() + Q.adj_ptr[u];
        auto e = Q.adj_idx.begin() + Q.adj_ptr[u + 1];
        return std::binary_search(b, e, v);
    };

    greedy_fill();
    int best_w = cur_w;
    std::vector<int> best_orbs = members;
    std::vector<uint32_t> tabu(M, 0);
    uint32_t step = 0;
    std::vector<int> freed;
    freed.reserve(4096);

    auto time_up = [&]() {
        auto now = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::milli>(now - t0).count() >= time_ms;
    };

    while (!time_up()) {
        // Tabu (1, k) and (1, 1) swaps
        for (int iter = 0; iter < 50; ++iter) {
            if ((iter & 15) == 0 && time_up()) break;
            step++;
            if (members.empty()) break;

            int best_u = -1, best_v1 = -1, best_v2 = -1;
            int best_dw = -1000000;
            int ns = std::min((int)members.size(), 16);
            for (int s = 0; s < ns; ++s) {
                int u = members[rng() % members.size()];
                int wu = Q.weight[u];
                freed.clear();
                for (size_t i = Q.adj_ptr[u]; i < Q.adj_ptr[u + 1]; ++i) {
                    int w = Q.adj_idx[i];
                    if (conf[w] == 1 && tabu[w] <= step) freed.push_back(w);
                }
                int nf = (int)freed.size();
                if (nf == 0) continue;
                // Check improving (1, 2) pair
                if (nf >= 2) {
                    int lim = std::min(nf, 12);
                    for (int i = 0; i < lim; ++i) {
                        for (int j = i + 1; j < nf; ++j) {
                            int dw = Q.weight[freed[i]] + Q.weight[freed[j]] - wu;
                            if (dw > best_dw && !is_q_adj(freed[i], freed[j])) {
                                best_dw = dw;
                                best_u = u; best_v1 = freed[i]; best_v2 = freed[j];
                                if (dw > 0) goto apply_q_move;
                            }
                        }
                    }
                }
                // Check (1, 1) move
                int kchk = std::min(nf, 6);
                for (int i = 0; i < kchk; ++i) {
                    int v = freed[rng() % nf];
                    int dw = Q.weight[v] - wu;
                    if (dw > best_dw || (dw == best_dw && (rng() & 1))) {
                        best_dw = dw;
                        best_u = u; best_v1 = v; best_v2 = -1;
                    }
                }
            }
        apply_q_move:
            if (best_u != -1) {
                rem_orb(best_u);
                tabu[best_u] = step + 10 + (rng() % 10);
                add_orb(best_v1);
                if (best_v2 != -1) add_orb(best_v2);
                greedy_fill();
                if (cur_w > best_w) {
                    best_w = cur_w;
                    best_orbs = members;
                }
            }
        }
        // Ruin and recreate
        if (!members.empty()) {
            if (cur_w < best_w - std::max(Q.group_order * 2, best_w / 25) && (rng() % 2 == 0)) {
                while (!members.empty()) rem_orb(members.back());
                for (int u : best_orbs) add_orb(u);
            }
            int kr = std::max(2, ((int)members.size() * ruin_pct) / 100);
            for (int i = 0; i < kr && !members.empty(); ++i) {
                rem_orb(members[rng() % members.size()]);
            }
            greedy_fill();
            if (cur_w > best_w) {
                best_w = cur_w;
                best_orbs = members;
            }
        }
    }
    return {best_w, best_orbs};
}

// Full-graph symmetry-breaking refinement on C_q^{boxtimes d} (on-the-fly neighbors, <150MB even at d=8!)
static std::vector<int> refine_full_graph(
    const TorusMeta& T, const std::vector<int>& init_verts,
    int seed, double time_ms, int ruin_pct) {
    auto t0 = std::chrono::steady_clock::now();
    std::mt19937_64 rng((uint64_t)seed * 6364136223846793005ULL + 1ULL);
    int N = T.N, deg = T.deg;

    std::vector<uint8_t> in_set(N, 0);
    std::vector<uint16_t> conf(N, 0);
    std::vector<int> members;
    members.reserve(init_verts.size() * 2 + 128);
    std::vector<int> mem_pos(N, -1);

    // Maintain zero-conflict list ONLY when needed via local freed buffer (saves scanning N=5.76M!)
    std::vector<int> avail;
    avail.reserve(65536);
    std::vector<int> avail_pos(N, -1);
    std::vector<int32_t> nb_buf(deg);

    auto avail_add = [&](int v) {
        if (avail_pos[v] == -1 && !in_set[v] && conf[v] == 0) {
            avail_pos[v] = (int)avail.size();
            avail.push_back(v);
        }
    };
    auto avail_rem = [&](int v) {
        int p = avail_pos[v];
        if (p != -1) {
            int last = avail.back();
            avail[p] = last; avail_pos[last] = p;
            avail.pop_back(); avail_pos[v] = -1;
        }
    };
    auto add_v = [&](int v) {
        in_set[v] = 1;
        avail_rem(v);
        mem_pos[v] = (int)members.size();
        members.push_back(v);
        T.get_neighbors(v, nb_buf.data());
        for (int m = 0; m < deg; ++m) {
            int u = nb_buf[m];
            if (conf[u] == 0) avail_rem(u);
            conf[u]++;
        }
    };
    auto rem_v = [&](int v) {
        in_set[v] = 0;
        int p = mem_pos[v];
        int last = members.back();
        members[p] = last; mem_pos[last] = p;
        members.pop_back(); mem_pos[v] = -1;
        T.get_neighbors(v, nb_buf.data());
        for (int m = 0; m < deg; ++m) {
            int u = nb_buf[m];
            conf[u]--;
            if (conf[u] == 0 && !in_set[u]) avail_add(u);
        }
        avail_add(v);
    };

    // Load initial seed
    for (int v : init_verts) add_v(v);
    // Initial full scan for any uncovered zero-conflict vertices
    for (int v = 0; v < N; ++v) {
        if (!in_set[v] && conf[v] == 0) avail_add(v);
    }

    auto greedy_fill = [&]() {
        while (!avail.empty()) {
            int v = avail[rng() % avail.size()];
            add_v(v);
        }
    };
    greedy_fill();

    std::vector<int> best_verts = members;
    int best_sz = (int)members.size();
    std::vector<uint32_t> tabu(N, 0);
    uint32_t step = 0;
    std::vector<int> freed;
    freed.reserve(deg);

    auto time_up = [&]() {
        auto now = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::milli>(now - t0).count() >= time_ms;
    };

    // Initial full (1,2)-swap exhaustion
    auto exhaust_12 = [&](int max_passes) {
        for (int pass = 0; pass < max_passes; ++pass) {
            if (time_up()) break;
            bool imp = false;
            int msz = (int)members.size();
            int start = (int)(rng() % std::max(1, msz));
            for (int k = 0; k < msz; ++k) {
                if ((k & 127) == 0 && time_up()) break;
                int u = members[(start + k) % (int)members.size()];
                T.get_neighbors(u, nb_buf.data());
                freed.clear();
                for (int m = 0; m < deg; ++m) {
                    int w = nb_buf[m];
                    if (conf[w] == 1) freed.push_back(w);
                }
                int nf = (int)freed.size();
                if (nf < 2) continue;
                int v1 = -1, v2 = -1;
                int lim = std::min(nf, 24);
                for (int i = 0; i < lim && v1 == -1; ++i) {
                    for (int j = i + 1; j < nf; ++j) {
                        if (!T.is_adj_verts(freed[i], freed[j])) {
                            v1 = freed[i]; v2 = freed[j];
                            break;
                        }
                    }
                }
                if (v1 != -1) {
                    rem_v(u);
                    add_v(v1);
                    add_v(v2);
                    greedy_fill();
                    imp = true;
                    if ((int)members.size() > best_sz) {
                        best_sz = (int)members.size();
                        best_verts = members;
                    }
                    break;
                }
            }
            if (!imp) break;
        }
    };

    exhaust_12(10);

    while (!time_up()) {
        // Plateau (1,1) + opportunistic (1,2) walk
        int psteps = (T.d <= 6) ? 60 : 25;
        for (int ps = 0; ps < psteps; ++ps) {
            if ((ps & 7) == 0 && time_up()) break;
            step++;
            if (members.empty()) break;
            int best_u = -1, best_v1 = -1, best_v2 = -1;
            int best_nf = -1;
            int ns = (T.d <= 6) ? 14 : 8;
            for (int s = 0; s < ns; ++s) {
                int u = members[rng() % members.size()];
                T.get_neighbors(u, nb_buf.data());
                freed.clear();
                for (int m = 0; m < deg; ++m) {
                    int w = nb_buf[m];
                    if (conf[w] == 1 && tabu[w] <= step) freed.push_back(w);
                }
                int nf = (int)freed.size();
                if (nf == 0) continue;
                if (nf >= 2) {
                    for (int i = 0; i < std::min(nf, 10); ++i) {
                        for (int j = i + 1; j < nf; ++j) {
                            if (!T.is_adj_verts(freed[i], freed[j])) {
                                best_u = u; best_v1 = freed[i]; best_v2 = freed[j];
                                goto apply_full_move;
                            }
                        }
                    }
                }
                if (nf > best_nf || (nf == best_nf && (rng() & 1))) {
                    best_nf = nf;
                    best_u = u;
                    best_v1 = freed[rng() % nf];
                    best_v2 = -1;
                }
            }
        apply_full_move:
            if (best_u != -1) {
                rem_v(best_u);
                tabu[best_u] = step + 12 + (rng() % 12);
                add_v(best_v1);
                if (best_v2 != -1) add_v(best_v2);
                greedy_fill();
                if ((int)members.size() > best_sz) {
                    best_sz = (int)members.size();
                    best_verts = members;
                }
            }
        }

        // Spatial ruin-and-recreate around a random member (localized cavity unjamming!)
        if (!members.empty() && !time_up()) {
            if ((int)members.size() < best_sz - std::max(3, best_sz / 40) && (rng() % 2 == 0)) {
                while (!members.empty()) rem_v(members.back());
                for (int v : best_verts) add_v(v);
            }
            int kr = std::max(2, std::min(40, ((int)members.size() * ruin_pct) / 100));
            int center = members[rng() % members.size()];
            int8_t cc[8], cu[8];
            T.decode(center, cc);
            std::vector<std::pair<int, int>> dists;
            dists.reserve(members.size());
            for (int u : members) {
                T.decode(u, cu);
                int l1 = 0;
                for (int j = 0; j < T.d; ++j) {
                    int df = std::abs((int)cc[j] - (int)cu[j]);
                    l1 += std::min(df, T.q - df);
                }
                dists.push_back({l1, u});
            }
            int k_act = std::min(kr, (int)dists.size());
            std::nth_element(dists.begin(), dists.begin() + k_act, dists.end());
            for (int i = 0; i < k_act; ++i) rem_v(dists[i].second);
            greedy_fill();
            exhaust_12(2);
            if ((int)members.size() > best_sz) {
                best_sz = (int)members.size();
                best_verts = members;
            }
        }
    }

    // Strict 0-conflict verification of best_verts!
    std::vector<uint8_t> chk(N, 0);
    for (int v : best_verts) {
        if (chk[v]) { std::fprintf(stderr, "FATAL: dup vertex\n"); std::exit(3); }
        chk[v] = 1;
    }
    for (int v : best_verts) {
        T.get_neighbors(v, nb_buf.data());
        for (int m = 0; m < deg; ++m) {
            if (chk[nb_buf[m]]) { std::fprintf(stderr, "FATAL: conflict in refined set!\n"); std::exit(4); }
        }
    }
    return best_verts;
}

int main(int argc, char** argv) {
    if (argc < 9) {
        std::fprintf(stderr,
            "Usage: %s <q> <d> <group> <n_qseeds> <q_ms> <n_refine> <ref_ms> <threads> [save_best_path]\n",
            argv[0]);
        return 1;
    }
    int q = std::atoi(argv[1]);
    int d = std::atoi(argv[2]);
    std::string gname(argv[3]);
    int n_qseeds = std::atoi(argv[4]);
    double q_ms = std::atof(argv[5]);
    int n_refine = std::atoi(argv[6]);
    double ref_ms = std::atof(argv[7]);
    int threads = std::min(5, std::atoi(argv[8]));
    std::string save_path = (argc >= 10) ? std::string(argv[9]) : "";
    omp_set_num_threads(threads);

    auto t0 = std::chrono::steady_clock::now();
    TorusMeta T;
    T.init(q, d);
    auto G = build_group(d, gname);
    QuotientGraph Q = build_quotient(T, G);
    double build_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // Parallel quotient cold-seed generation
    std::vector<std::pair<int, std::vector<int>>> q_res(n_qseeds);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int s = 0; s < n_qseeds; ++s) {
        q_res[s] = solve_quotient_mwis(Q, 1000 + s, q_ms, 12);
    }

    // Sort quotient seeds descending by weight
    std::vector<int> order(n_qseeds);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return q_res[a].first > q_res[b].first; });

    int q_best = q_res[order[0]].first;
    double q_mean = 0.0;
    for (const auto& r : q_res) q_mean += r.first;
    q_mean /= (double)n_qseeds;

    // Unpack top n_refine distinct quotient cold seeds and run symmetry-breaking full-graph refinement
    int kref = std::min(n_refine, n_qseeds);
    std::vector<std::vector<int>> unpacked(kref);
    for (int i = 0; i < kref; ++i) {
        const auto& orbs = q_res[order[i]].second;
        std::vector<int> vs;
        vs.reserve(q_res[order[i]].first);
        std::vector<uint8_t> seen(T.N, 0);
        for (int oid : orbs) {
            int rep = Q.rep[oid];
            for (const auto& g : G) {
                int u = T.apply_elem(rep, g);
                if (!seen[u]) { seen[u] = 1; vs.push_back(u); }
            }
        }
        unpacked[i] = std::move(vs);
    }

    std::vector<std::vector<int>> refined(kref);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < kref; ++i) {
        if (ref_ms > 0.0) {
            refined[i] = refine_full_graph(T, unpacked[i], 5000 + i, ref_ms, (d <= 6) ? 8 : 3);
        } else {
            refined[i] = unpacked[i];
        }
    }

    int best_ref_idx = 0;
    for (int i = 1; i < kref; ++i) {
        if (refined[i].size() > refined[best_ref_idx].size()) best_ref_idx = i;
    }
    int ref_best = (kref > 0) ? (int)refined[best_ref_idx].size() : q_best;

    // Optionally save best witness vertices (flat ints) for exact Python FFT / inheritance audit
    if (!save_path.empty() && kref > 0) {
        std::ofstream ofs(save_path);
        for (int v : refined[best_ref_idx]) ofs << v << "\n";
    }

    double tot_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf(
        "{\"q\": %d, \"d\": %d, \"group\": \"%s\", \"group_order\": %d, "
        "\"n_total_orbits\": %d, \"n_valid_orbits\": %d, \"q_edges\": %zu, "
        "\"build_s\": %.3f, \"n_qseeds\": %d, \"q_best\": %d, \"q_mean\": %.2f, "
        "\"n_refine\": %d, \"ref_best\": %d, \"ref_sizes\": [",
        q, d, gname.c_str(), Q.group_order, Q.n_total_orbits, Q.n_orbits,
        Q.adj_idx.size() / 2, build_s, n_qseeds, q_best, q_mean, kref, ref_best);
    for (int i = 0; i < kref; ++i) {
        std::printf("%zu%s", refined[i].size(), (i + 1 < kref) ? ", " : "");
    }
    std::printf("], \"q_top_weights\": [");
    for (int i = 0; i < std::min(10, n_qseeds); ++i) {
        std::printf("%d%s", q_res[order[i]].first, (i + 1 < std::min(10, n_qseeds)) ? ", " : "");
    }
    std::printf("], \"total_s\": %.2f}\n", tot_s);
    return 0;
}
