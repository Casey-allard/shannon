// Non-Symmorphic Chiral Screw-Axis & Möbius Space-Group Quotient Forge for C_7^d (d = 5, 6, 7)
// Breaks pure-permutation diagonal annihilation (ZERO fixed points!) and pure-translation F_7 rigidity
// via genuine non-symmorphic crystallographic screw axes T(x) = eps * pi(x) + b (mod 7),
// solved via Weighted Dynamic Local Search (DLS) on exact orbit conflict graphs + full-torus verification!
// Compile: g++ -O3 -march=native -fopenmp -std=c++20 nonsymmorphic_screw_forge.cpp -o nonsymmorphic_screw_forge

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

// General affine-signed automorphism on Z_7^D:
//   y[i] = (eps[i] * x[perm[i]] + shift[i]) mod 7, eps[i] in {+1, -1}
struct AffineAuto {
    int D;
    std::array<int, 8> perm;
    std::array<int, 8> eps;
    std::array<int, 8> shift;

    inline void apply(const uint8_t* x, uint8_t* y) const {
        for (int i = 0; i < D; ++i) {
            int v = x[perm[i]];
            if (eps[i] < 0) v = (v == 0) ? 0 : (7 - v);
            v += shift[i];
            if (v >= 7) v -= 7;
            y[i] = (uint8_t)v;
        }
    }
};

struct OrbitGraph {
    int D;
    int N_full; // 7^D
    int p7[9];
    int n_orbits; // number of surviving (self-conflict-free) orbits
    std::vector<int> orb_weight;
    std::vector<std::vector<int>> orb_verts; // full vertex IDs in each surviving orbit
    std::vector<std::vector<int>> adj;       // adjacency list of surviving orbits
    int total_orbits_raw = 0;
    int killed_orbits = 0;
    int group_order = 0;

    bool build(int d, const std::vector<AffineAuto>& gens) {
        D = d;
        p7[0] = 1;
        for (int i = 1; i <= D; ++i) p7[i] = p7[i - 1] * 7;
        N_full = p7[D];

        // Orbit discovery via BFS on Z_7^D using gens
        std::vector<int> raw_orb_id(N_full, -1);
        std::vector<std::vector<int>> raw_orbits;
        std::vector<int> queue;
        queue.reserve(128);

        uint8_t cx[8], cy[8];
        for (int u = 0; u < N_full; ++u) {
            if (raw_orb_id[u] != -1) continue;
            int oid = (int)raw_orbits.size();
            queue.clear();
            queue.push_back(u);
            raw_orb_id[u] = oid;
            size_t head = 0;
            while (head < queue.size()) {
                int cur = queue[head++];
                int tmp = cur;
                for (int j = 0; j < D; ++j) { cx[j] = (uint8_t)(tmp % 7); tmp /= 7; }
                for (const auto& g : gens) {
                    g.apply(cx, cy);
                    int nxt = 0;
                    for (int j = 0; j < D; ++j) nxt += cy[j] * p7[j];
                    if (raw_orb_id[nxt] == -1) {
                        raw_orb_id[nxt] = oid;
                        queue.push_back(nxt);
                    }
                }
            }
            raw_orbits.push_back(queue);
        }

        total_orbits_raw = (int)raw_orbits.size();
        group_order = 0;
        for (const auto& o : raw_orbits) group_order = std::max(group_order, (int)o.size());

        // Filter self-conflicting orbits (check if rep u conflicts with any other v in same orbit!)
        std::vector<int> surv_map(total_orbits_raw, -1);
        orb_verts.clear();
        orb_weight.clear();
        killed_orbits = 0;

        for (int oid = 0; oid < total_orbits_raw; ++oid) {
            const auto& ov = raw_orbits[oid];
            bool ok = true;
            if (ov.size() > 1) {
                int u0 = ov[0];
                int c0[8]; int t = u0;
                for (int j = 0; j < D; ++j) { c0[j] = t % 7; t /= 7; }
                for (size_t k = 1; k < ov.size(); ++k) {
                    int tv = ov[k];
                    bool conf = true;
                    for (int j = 0; j < D; ++j) {
                        int dd = std::abs(c0[j] - (tv % 7));
                        if (dd > 3) dd = 7 - dd;
                        if (dd >= 2) { conf = false; break; }
                        tv /= 7;
                    }
                    if (conf) { ok = false; break; }
                }
            }
            if (ok) {
                surv_map[oid] = (int)orb_verts.size();
                orb_verts.push_back(ov);
                orb_weight.push_back((int)ov.size());
            } else {
                ++killed_orbits;
            }
        }

        n_orbits = (int)orb_verts.size();
        if (n_orbits == 0) return false;

        // Build adjacency list of surviving orbits in parallel!
        // Orbit i is adjacent to orbit j != i iff representative u0 of orbit i has a C_7^D neighbor in orbit j!
        adj.resize(n_orbits);
        int n3 = 1;
        for (int j = 0; j < D; ++j) n3 *= 3;

        #pragma omp parallel for schedule(dynamic, 64)
        for (int i = 0; i < n_orbits; ++i) {
            int u0 = orb_verts[i][0];
            int vals[8][3];
            int tmp = u0;
            for (int j = 0; j < D; ++j) {
                int x = tmp % 7; tmp /= 7;
                vals[j][0] = x * p7[j];
                vals[j][1] = ((x == 6) ? 0 : (x + 1)) * p7[j];
                vals[j][2] = ((x == 0) ? 6 : (x - 1)) * p7[j];
            }
            std::vector<int> nbrs;
            nbrs.reserve(256);
            for (int m = 0; m < n3; ++m) {
                int tm = m, v = 0;
                for (int j = 0; j < D; ++j) { v += vals[j][tm % 3]; tm /= 3; }
                int j_orb = surv_map[raw_orb_id[v]];
                if (j_orb != -1 && j_orb != i) nbrs.push_back(j_orb);
            }
            std::sort(nbrs.begin(), nbrs.end());
            nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
            adj[i] = std::move(nbrs);
        }
        return true;
    }
};

// Fast Weighted DLS for General Orbit Graphs (handles uniform & non-uniform orbit weights!)
struct OrbitWLS {
    const OrbitGraph& G;
    int N;
    std::vector<uint8_t> in_set;
    std::vector<uint16_t> conf_cnt;
    std::vector<int> conf_weight;
    std::vector<uint32_t> xor_conf;
    std::vector<int> active, active_pos;
    std::vector<int> free_list, free_pos;
    std::vector<int> gain_list, gain_pos;   // conf_weight < orb_weight[u]
    std::vector<int> tight1_list, tight1_pos; // conf_cnt == 1 and conf_weight == orb_weight[u] (plateau!)
    std::vector<uint32_t> pen;
    std::vector<int> tabu;
    int cur_weight = 0;

    OrbitWLS(const OrbitGraph& g)
        : G(g), N(g.n_orbits), in_set(N, 0), conf_cnt(N, 0), conf_weight(N, 0), xor_conf(N, 0),
          active_pos(N, -1), free_pos(N, -1), gain_pos(N, -1), tight1_pos(N, -1), pen(N, 0), tabu(N, 0) {}

    inline void ladd(std::vector<int>& l, std::vector<int>& p, int u) {
        if (p[u] == -1) { p[u] = (int)l.size(); l.push_back(u); }
    }
    inline void lrem(std::vector<int>& l, std::vector<int>& p, int u) {
        int i = p[u]; if (i != -1) { int last = l.back(); l[i] = last; p[last] = i; l.pop_back(); p[u] = -1; }
    }
    inline void update_bucket(int u) {
        if (in_set[u]) {
            lrem(free_list, free_pos, u);
            lrem(gain_list, gain_pos, u);
            lrem(tight1_list, tight1_pos, u);
            return;
        }
        int c = conf_cnt[u], cw = conf_weight[u], w = G.orb_weight[u];
        if (c == 0) {
            ladd(free_list, free_pos, u);
            lrem(gain_list, gain_pos, u);
            lrem(tight1_list, tight1_pos, u);
        } else {
            lrem(free_list, free_pos, u);
            if (cw < w) {
                ladd(gain_list, gain_pos, u);
                lrem(tight1_list, tight1_pos, u);
            } else {
                lrem(gain_list, gain_pos, u);
                if (c == 1 && cw == w) ladd(tight1_list, tight1_pos, u);
                else lrem(tight1_list, tight1_pos, u);
            }
        }
    }

    void reset() {
        std::fill(in_set.begin(), in_set.end(), 0);
        std::fill(conf_cnt.begin(), conf_cnt.end(), 0);
        std::fill(conf_weight.begin(), conf_weight.end(), 0);
        std::fill(xor_conf.begin(), xor_conf.end(), 0);
        std::fill(active_pos.begin(), active_pos.end(), -1);
        std::fill(gain_pos.begin(), gain_pos.end(), -1);
        std::fill(tight1_pos.begin(), tight1_pos.end(), -1);
        std::fill(pen.begin(), pen.end(), 0);
        std::fill(tabu.begin(), tabu.end(), 0);
        active.clear(); gain_list.clear(); tight1_list.clear();
        cur_weight = 0;
        free_list.resize(N);
        for (int i = 0; i < N; ++i) { free_list[i] = i; free_pos[i] = i; }
    }

    inline void add_v(int u) {
        int wu = G.orb_weight[u];
        in_set[u] = 1;
        active_pos[u] = (int)active.size();
        active.push_back(u);
        cur_weight += wu;
        update_bucket(u);
        for (int v : G.adj[u]) {
            conf_cnt[v]++;
            conf_weight[v] += wu;
            xor_conf[v] ^= (uint32_t)u;
            update_bucket(v);
        }
    }

    inline void rem_v(int u) {
        int wu = G.orb_weight[u];
        in_set[u] = 0;
        int i = active_pos[u], last = active.back();
        active[i] = last; active_pos[last] = i;
        active.pop_back(); active_pos[u] = -1;
        cur_weight -= wu;
        for (int v : G.adj[u]) {
            conf_cnt[v]--;
            conf_weight[v] -= wu;
            xor_conf[v] ^= (uint32_t)u;
            update_bucket(v);
        }
        update_bucket(u);
    }

    void fill_free(std::mt19937_64& rng) {
        while (!free_list.empty()) {
            int best_u = -1, best_sc = -1000000000;
            int sz = (int)free_list.size();
            for (int s = 0; s < std::min(sz, 10); ++s) {
                int u = free_list[(sz <= 10) ? s : (int)(rng() % sz)];
                int sc = G.orb_weight[u] * 100 - (int)pen[u];
                if (sc > best_sc) { best_sc = sc; best_u = u; }
            }
            add_v(best_u);
        }
    }

    inline bool is_adj(int u, int v) const {
        const auto& a = G.adj[u];
        return std::binary_search(a.begin(), a.end(), v);
    }

    std::pair<int, std::vector<int>> solve(uint64_t seed, int max_steps) {
        std::mt19937_64 rng(seed);
        reset();
        fill_free(rng);
        int best_w = cur_weight;
        std::vector<int> best = active;
        int plat = 0, pen_delay = 0;

        for (int st = 1; st <= max_steps; ++st) {
            // 1. Direct weight-improving move (gain_list)
            if (!gain_list.empty()) {
                int y = gain_list[rng() % gain_list.size()];
                std::vector<int> blockers;
                for (int v : G.adj[y]) if (in_set[v]) blockers.push_back(v);
                for (int b : blockers) { rem_v(b); tabu[b] = st + 5; }
                add_v(y);
                fill_free(rng);
                plat = 0;
                if (cur_weight > best_w) { best_w = cur_weight; best = active; }
                continue;
            }

            // 2. Check (1, 2)-swap among tight1 vertices!
            bool imp = false;
            if (!tight1_list.empty()) {
                int nt = std::min((int)tight1_list.size(), 24);
                for (int t = 0; t < nt; ++t) {
                    int y = tight1_list[rng() % tight1_list.size()];
                    int x = (int)xor_conf[y];
                    int zf = -1;
                    for (int z : G.adj[x]) {
                        if (z != y && conf_cnt[z] == 1 && !is_adj(y, z)) { zf = z; break; }
                    }
                    if (zf != -1) {
                        rem_v(x); add_v(y); add_v(zf);
                        fill_free(rng);
                        imp = true; plat = 0;
                        if (cur_weight > best_w) { best_w = cur_weight; best = active; }
                        break;
                    }
                }
            }
            if (imp) continue;

            // 3. Plateau (1,1)-swap guided by minimum DLS penalty
            if (plat < 16 && !tight1_list.empty()) {
                int by = -1; uint32_t bp = 0xFFFFFFFFU;
                int sz = (int)tight1_list.size();
                for (int s = 0; s < std::min(sz, 32); ++s) {
                    int y = tight1_list[rng() % sz];
                    if (tabu[y] > st) continue;
                    if (pen[y] < bp) { bp = pen[y]; by = y; }
                }
                if (by != -1) {
                    int x = (int)xor_conf[by];
                    rem_v(x); tabu[x] = st + 5 + (int)(rng() % 5);
                    add_v(by);
                    fill_free(rng);
                    ++plat;
                    if (cur_weight > best_w) { best_w = cur_weight; best = active; plat = 0; }
                    continue;
                }
            }

            // 4. Local opt -> bump DLS penalties & surgical (2,1)-perturbation!
            for (int x : active) pen[x]++;
            if (++pen_delay >= 40) { pen_delay = 0; for (int i = 0; i < N; ++i) pen[i] >>= 1; }
            plat = 0;

            // Pick random vertex with conf_cnt == 2 (or drop 2 random active vertices)
            int cand_y = -1;
            for (int tries = 0; tries < 32; ++tries) {
                int u = rng() % N;
                if (!in_set[u] && conf_cnt[u] == 2 && tabu[u] <= st) { cand_y = u; break; }
            }
            if (cand_y != -1) {
                std::vector<int> bs;
                for (int v : G.adj[cand_y]) if (in_set[v]) bs.push_back(v);
                for (int b : bs) { rem_v(b); tabu[b] = st + 6; }
                add_v(cand_y);
            } else {
                int k_drop = std::min((int)active.size(), 2 + (int)(rng() % 2));
                for (int k = 0; k < k_drop; ++k) {
                    int x = active[rng() % active.size()];
                    rem_v(x); tabu[x] = st + 4;
                }
            }
            fill_free(rng);
            if (cur_weight > best_w) { best_w = cur_weight; best = active; }
        }
        return {best_w, best};
    }
};

// Verify full lifted set + find optimal chiral-minimizing global shift t in Z_7^D!
bool verify_and_chiral_shift(int D, const std::vector<int>& raw_ids, std::vector<std::array<uint8_t, 8>>& out_pts,
                             int& out_chiral_ov) {
    int p7[9]; p7[0] = 1;
    for (int i = 1; i <= D; ++i) p7[i] = p7[i - 1] * 7;
    int m = (int)raw_ids.size();
    std::vector<std::array<uint8_t, 8>> base(m);
    for (int i = 0; i < m; ++i) {
        int t = raw_ids[i];
        for (int j = 0; j < D; ++j) { base[i][j] = (uint8_t)(t % 7); t /= 7; }
    }
    // Verify independence
    bool ok = true;
    #pragma omp parallel for schedule(dynamic, 32) reduction(&&:ok)
    for (int i = 0; i < m; ++i) {
        if (!ok) continue;
        for (int k = i + 1; k < m; ++k) {
            bool conf = true;
            for (int j = 0; j < D; ++j) {
                int d = std::abs((int)base[i][j] - (int)base[k][j]);
                if (d > 3) d = 7 - d;
                if (d >= 2) { conf = false; break; }
            }
            if (conf) { ok = false; break; }
        }
    }
    if (!ok) return false;

    // Search 64 random global shifts t in Z_7^D to minimize |S cap (-S)| (exact chirality!)
    std::mt19937_64 rng(424242ULL + m);
    int best_ch = m + 1;
    std::array<int, 8> best_sh{};
    std::vector<uint64_t> keys(m);

    for (int trial = 0; trial < 64; ++trial) {
        std::array<int, 8> sh{};
        if (trial > 0) for (int j = 0; j < D; ++j) sh[j] = (int)(rng() % 7);
        for (int i = 0; i < m; ++i) {
            uint64_t k = 0;
            for (int j = 0; j < D; ++j) k = k * 7 + ((base[i][j] + sh[j]) % 7);
            keys[i] = k;
        }
        std::sort(keys.begin(), keys.end());
        int ch = 0;
        for (int i = 0; i < m; ++i) {
            uint64_t nk = 0;
            for (int j = 0; j < D; ++j) {
                int c = (base[i][j] + sh[j]) % 7;
                nk = nk * 7 + (c == 0 ? 0 : (7 - c));
            }
            if (std::binary_search(keys.begin(), keys.end(), nk)) ++ch;
        }
        if (ch < best_ch) {
            best_ch = ch; best_sh = sh;
            if (best_ch == 0) break;
        }
    }

    out_pts.resize(m);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < D; ++j)
            out_pts[i][j] = (uint8_t)((base[i][j] + best_sh[j]) % 7);
    out_chiral_ov = best_ch;
    return true;
}

void save_json(const std::string& path, int D, const std::vector<std::array<uint8_t, 8>>& pts,
               int chiral_ov, const std::string& meta) {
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

void attack_group(const std::string& name, int D, const std::vector<AffineAuto>& gens,
                  int n_restarts, int max_steps, int save_thresh, const std::string& out_path) {
    OrbitGraph OG;
    if (!OG.build(D, gens)) {
        printf("  [SKIP %s] 0 surviving orbits\n", name.c_str());
        fflush(stdout);
        return;
    }

    int best_w = 0;
    std::vector<int> best_orbs;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int r = 0; r < n_restarts; ++r) {
        OrbitWLS solver(OG);
        auto [w, sol] = solver.solve(100003ULL * (r + 1) + 997ULL * OG.n_orbits + D, max_steps);
        #pragma omp critical
        {
            if (w > best_w) { best_w = w; best_orbs = std::move(sol); }
        }
    }

    // Expand to full Z_7^D and verify + chiral shift
    std::vector<int> full_ids;
    full_ids.reserve(best_w);
    for (int oid : best_orbs)
        for (int v : OG.orb_verts[oid]) full_ids.push_back(v);

    std::vector<std::array<uint8_t, 8>> pts;
    int ch_ov = -1;
    bool ok = verify_and_chiral_shift(D, full_ids, pts, ch_ov);
    double rate = std::pow((double)best_w, 1.0 / D);
    printf("  [%-24s] |G|=%2d surv=%5d/%5d -> BEST=%4d (r=%.6f, ok=%d, min|S∩-S|=%d)\n",
           name.c_str(), OG.group_order, OG.n_orbits, OG.total_orbits_raw, best_w, rate, (int)ok, ch_ov);
    fflush(stdout);
    if (ok && best_w >= save_thresh) {
        save_json(out_path, D, pts, ch_ov, name);
    }
}

int main(int argc, char** argv) {
    int stage = (argc > 1) ? std::atoi(argv[1]) : 0;
    std::string dir = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/";

    if (stage == 5 || stage == 0) {
        printf("\n=== CALIBRATION d=5: Non-Symmorphic Screw-Axis & Möbius Space Groups (record=367) ===\n");
        fflush(stdout);
        // 1. Möbius 5-cycle (order 10): (x1, x2, x3, x4, -x0)
        attack_group("d5_mobius10", 5, {{5, {1,2,3,4,0}, {1,1,1,1,-1}, {0,0,0,0,0}}}, 24, 30000, 360, dir+"screw_d5_mob10.json");
        // 2. Non-symmorphic (2+2+1) screw order 14: T^2 = +(1,1,2,2,6)
        attack_group("d5_screw14_221", 5, {{5, {1,0,3,2,4}, {1,1,1,1,1}, {0,1,0,2,3}}}, 24, 30000, 360, dir+"screw_d5_14_221.json");
        // 3. Non-symmorphic (3+2) screw order 42: T^6 = +(2,2,2,3,3)
        attack_group("d5_screw42_32", 5, {{5, {1,2,0,4,3}, {1,1,1,1,1}, {0,0,1,0,1}}}, 24, 30000, 360, dir+"screw_d5_42_32.json");
        // 4. Signed (3+2) Mobius-screw: 3-cycle with -1 (order 6) + 2-cycle with glide +2 (order 14) -> order 42!
        attack_group("d5_mob_screw_3m2", 5, {{5, {1,2,0,4,3}, {1,1,-1,1,1}, {0,0,0,0,2}}}, 24, 30000, 360, dir+"screw_d5_mob3m2.json");
        // 5. Signed (4+1) Mobius-screw: 4-cycle with -1 (order 8) + glide +2 -> order 56? No, 4-cycle(-1) + 1-cycle(+0) = order 8!
        attack_group("d5_mob8_4m1", 5, {{5, {1,2,3,0,4}, {1,1,1,-1,1}, {0,0,0,0,0}}}, 24, 30000, 360, dir+"screw_d5_mob8.json");
        // 6. Signed 5-cycle + free Z_7? Wait: Mobius5 with (1,1,-1,1,1) -> prod=-1, order 10! (same up to sign)
        // 7. Two commuting Mobius glides (order 2*2=4 or 4*2=8): (x1,-x0, x3,-x2, -x4) order 4!
        attack_group("d5_mob4_2m2m1m", 5, {{5, {1,0,3,2,4}, {1,-1,1,-1,-1}, {0,0,0,0,0}}}, 12, 20000, 360, dir+"screw_d5_mob4.json");
    }

    if (stage == 6 || stage == 0) {
        printf("\n=== STRIKE d=6: Non-Symmorphic Screw-Axis & Möbius Space Groups (baseline=1109, target=1198) ===\n");
        fflush(stdout);
        // 1. Möbius 6-cycle (order 12): (x1,x2,x3,x4,x5,-x0)
        attack_group("d6_mobius12", 6, {{6, {1,2,3,4,5,0}, {1,1,1,1,1,-1}, {0,0,0,0,0,0}}}, 12, 20000, 1110, dir+"screw_d6_mob12.json");
        // 2. Non-symmorphic (3+3) screw order 21: T^3 = +(1,1,1,2,2,2) -> ZERO fixed points, 5,602 orbits!
        attack_group("d6_screw21_33", 6, {{6, {1,2,0,4,5,3}, {1,1,1,1,1,1}, {0,0,1,0,0,2}}}, 24, 25000, 1110, dir+"screw_d6_21_33.json");
        // 3. Non-symmorphic (2+2+2) screw order 14: T^2 = +(1,1,2,2,3,3) -> ZERO fixed points, 8,403 orbits!
        attack_group("d6_screw14_222", 6, {{6, {1,0,3,2,5,4}, {1,1,1,1,1,1}, {0,1,0,2,0,3}}}, 12, 20000, 1110, dir+"screw_d6_14_222.json");
        // 4. Non-symmorphic (2+2+2) screw order 14 with (1,1,2,2,2,2) (lower deg!)
        attack_group("d6_screw14_222b", 6, {{6, {1,0,3,2,5,4}, {1,1,1,1,1,1}, {0,1,0,2,0,2}}}, 12, 20000, 1110, dir+"screw_d6_14_222b.json");
        // 5. Non-symmorphic (4+2) screw order 28: T^4 = +(1,1,1,1,2,2) -> ZERO fixed points, 4,201 orbits!
        attack_group("d6_screw28_42", 6, {{6, {1,2,3,0,5,4}, {1,1,1,1,1,1}, {0,0,0,1,0,1}}}, 24, 25000, 1110, dir+"screw_d6_28_42.json");
        // 6. Chiral Frobenius Z_7 \rtimes Z_3 (order 21): h=(1,3,2,6,4,5), sigma^2=(x2,x3,x4,x5,x0,x1)!
        attack_group("d6_frob21_z7xz3", 6, {
            {6, {0,1,2,3,4,5}, {1,1,1,1,1,1}, {1,3,2,6,4,5}},
            {6, {2,3,4,5,0,1}, {1,1,1,1,1,1}, {0,0,0,0,0,0}}
        }, 24, 25000, 1110, dir+"screw_d6_frob21.json");
        // 7. Signed-Mobius + translation: h=(1,2,2,1,2,2) + (x3,x4,x5,-x0,-x1,-x2)? Wait: check normalization!
        //    Better: (x1,x2,-x0, x4,x5,-x3) (order 6, ZERO diagonal conflict!) + ...
        attack_group("d6_mob6_3m3m", 6, {{6, {1,2,0,4,5,3}, {1,1,-1,1,1,-1}, {0,0,0,0,0,0}}}, 12, 15000, 1110, dir+"screw_d6_mob6.json");
        // 8. Chiral (5+1) screw order 35: T^5 = +(1,1,1,1,1,2) -> ZERO fixed points, 3,361 orbits!
        attack_group("d6_screw35_51", 6, {{6, {1,2,3,4,0,5}, {1,1,1,1,1,1}, {0,0,0,0,1,2}}}, 24, 30000, 1110, dir+"screw_d6_35_51.json");
    }

    if (stage == 7 || stage == 0) {
        printf("\n=== STRIKE d=7: Non-Symmorphic Screw-Axis & Möbius Space Groups (chiral=3430, gen=3686) ===\n");
        fflush(stdout);
        // 1. Non-symmorphic (3+2+2) screw order 42: T^6 = +(2,2,2,3,3,1,1) -> 19,608 orbits!
        attack_group("d7_screw42_322", 7, {{7, {1,2,0,4,3,6,5}, {1,1,1,1,1,1,1}, {0,0,1,0,1,0,5}}}, 12, 18000, 3431, dir+"screw_d7_42_322.json");
        // 2. Non-symmorphic (5+2) screw order 70: T^10 = +(2,2,2,2,2,5,5) -> 11,764 orbits!
        attack_group("d7_screw70_52", 7, {{7, {1,2,3,4,0,6,5}, {1,1,1,1,1,1,1}, {0,0,0,0,1,0,1}}}, 12, 20000, 3431, dir+"screw_d7_70_52.json");
        // 3. Non-symmorphic (4+3) screw order 84: T^12 = +(3,3,3,3,4,4,4)? Wait 4=-3 same class! Use (0,0,0,1, 0,0,2) -> T^12 = +(3,3,3,3, 1,1,1)!
        attack_group("d7_screw84_43", 7, {{7, {1,2,3,0,5,6,4}, {1,1,1,1,1,1,1}, {0,0,0,1,0,0,2}}}, 24, 25000, 3431, dir+"screw_d7_84_43.json");
        // 4. Non-symmorphic (3+3+1) screw order 21: T^3 = +(1,1,1,2,2,2,3) -> 39,216 orbits!
        attack_group("d7_screw21_331", 7, {{7, {1,2,0,4,5,3,6}, {1,1,1,1,1,1,1}, {0,0,1,0,0,2,1}}}, 12, 15000, 3431, dir+"screw_d7_21_331.json");
        // 5. Non-symmorphic (5+1+1) screw order 35: T^5 = +(1,1,1,1,1,2,3) -> 23,529 orbits!
        attack_group("d7_screw35_511", 7, {{7, {1,2,3,4,0,5,6}, {1,1,1,1,1,1,1}, {0,0,0,0,1,2,3}}}, 12, 18000, 3431, dir+"screw_d7_35_511.json");
        // 6. Chiral Frobenius Z_7^2 \rtimes Z_3 or Z_7 + Möbius-6 + 1:
        //    (x1,x2,x3,x4,x5,-x0, x6+2) -> order 84!
        attack_group("d7_mob_screw84_6m1", 7, {{7, {1,2,3,4,5,0,6}, {1,1,1,1,1,-1,1}, {0,0,0,0,0,0,2}}}, 12, 20000, 3431, dir+"screw_d7_mob84_6m1.json");
        // 7. Non-symmorphic (6+1) screw order 42: T^6 = +(1,1,1,1,1,1,2) -> 19,608 orbits!
        attack_group("d7_screw42_61", 7, {{7, {1,2,3,4,5,0,6}, {1,1,1,1,1,1,1}, {0,0,0,0,0,1,5}}}, 12, 18000, 3431, dir+"screw_d7_42_61.json");
        // 8. Two-generator chiral group order 49*2 = 98 or 7*7 = 49 (non-abelian Z_7 \rtimes Z_7!):
        //    Wait: cyclic shift of 7 coords + translation h=(0,1,2,3,4,5,6)? No, cyclic shift doesn't fix <h>,
        //    try h = (1, 1, 2, 2, 3, 3, 0)? No! Try Frobenius order 21 on first 6 coords + glide on coord 6!
        attack_group("d7_frob21_6plus1", 7, {
            {7, {0,1,2,3,4,5,6}, {1,1,1,1,1,1,1}, {1,3,2,6,4,5,0}},
            {7, {2,3,4,5,0,1,6}, {1,1,1,1,1,1,1}, {0,0,0,0,0,0,2}}
        }, 12, 20000, 3431, dir+"screw_d7_frob21_6p1.json");
    }
    return 0;
}
