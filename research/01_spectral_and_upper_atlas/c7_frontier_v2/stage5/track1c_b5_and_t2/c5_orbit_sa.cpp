// Stage 5 Track 1C — Blazing-Fast Exact G-Equivariant Orbit Turbo SA over ALL 16,807 vertices of C_7^5 (32 cores)
// ZERO B_5 restriction! Simultaneously attacks 4 pure-permutation symmetry groups across 32 cores:
//   - C_5 (order 5, 8 cores): hunts 368 (73*5+3) / 370 (74*5) & NEW C_5-sym 367-crystals (|S1|>=15!)
//   - C_6 (order 6, 8 cores): hunts 368 (61*6+2) & NEW C_6-sym 367-crystals (61*6+1)!
//   - C_4 (order 4, 8 cores): hunts 368 (92*4)   & NEW C_4-sym 367-crystals (91*4+3)!
//   - C_3 (order 3, 8 cores): hunts 368 (122*3+2) & NEW C_3-sym 367-crystals (122*3+1)!
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <random>
#include <set>
#include <string>
#include <vector>
#include <omp.h>

static constexpr int V5 = 16807;
static constexpr int DEG = 243;

static uint16_t ADJ[V5][DEG];
static uint8_t COORD[V5][5];

static inline int enc5(int c0, int c1, int c2, int c3, int c4) {
    return (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
}

static inline bool is_adj_or_eq(int u, int v) {
    for (int k = 0; k < 5; ++k) {
        int d = std::abs((int)COORD[u][k] - (int)COORD[v][k]);
        if (d > 1 && d < 6) return false;
    }
    return true;
}

static void init_graph() {
    for (int u = 0; u < V5; ++u) {
        int x = u; for (int j = 4; j >= 0; --j) { COORD[u][j] = (uint8_t)(x % 7); x /= 7; }
    }
    for (int u = 0; u < V5; ++u) {
        int idx = 0;
        for (int d0 = -1; d0 <= 1; ++d0) { int c0 = (COORD[u][0]+d0+7)%7;
        for (int d1 = -1; d1 <= 1; ++d1) { int c1 = (COORD[u][1]+d1+7)%7;
        for (int d2 = -1; d2 <= 1; ++d2) { int c2 = (COORD[u][2]+d2+7)%7;
        for (int d3 = -1; d3 <= 1; ++d3) { int c3 = (COORD[u][3]+d3+7)%7;
        for (int d4 = -1; d4 <= 1; ++d4) { int c4 = (COORD[u][4]+d4+7)%7;
            ADJ[u][idx++] = (uint16_t)enc5(c0, c1, c2, c3, c4);
        }}}}}
    }
}

static bool verify_indep(const std::vector<int>& verts) {
    for (size_t i = 0; i < verts.size(); ++i) {
        int u = verts[i];
        for (size_t j = i + 1; j < verts.size(); ++j) {
            if (verts[j] == u || is_adj_or_eq(u, verts[j])) return false;
        }
    }
    return true;
}

struct OrbitGraph {
    std::string name;
    int order;
    int M;
    std::vector<std::vector<int>> orbits;
    std::vector<int> weight;
    std::vector<std::vector<int>> oadj; // closed neighborhood of orbit i (includes i itself!)
};

static OrbitGraph build_orbit_graph(const std::string& name, int order, std::function<std::array<int,5>(std::array<int,5>)> gen) {
    OrbitGraph og;
    og.name = name; og.order = order;
    std::vector<uint8_t> vis(V5, 0);
    for (int u = 0; u < V5; ++u) {
        if (vis[u]) continue;
        std::vector<int> orb;
        std::array<int,5> cur = {COORD[u][0], COORD[u][1], COORD[u][2], COORD[u][3], COORD[u][4]};
        for (int k = 0; k < order; ++k) {
            int id = enc5(cur[0], cur[1], cur[2], cur[3], cur[4]);
            if (std::find(orb.begin(), orb.end(), id) == orb.end()) orb.push_back(id);
            cur = gen(cur);
        }
        for (int x : orb) vis[x] = 1;
        if (verify_indep(orb)) {
            std::sort(orb.begin(), orb.end());
            og.orbits.push_back(orb);
            og.weight.push_back((int)orb.size());
        }
    }
    og.M = (int)og.orbits.size();
    std::vector<int> v2o(V5, -1);
    for (int i = 0; i < og.M; ++i) for (int x : og.orbits[i]) v2o[x] = i;
    og.oadj.resize(og.M);
    std::vector<uint8_t> mark(og.M, 0);
    for (int i = 0; i < og.M; ++i) {
        // Because G acts by graph automorphisms, orbit j conflicts with orbit i iff any neighbor of orbits[i][0] lies in j!
        int u0 = og.orbits[i][0];
        std::vector<int>& lst = og.oadj[i];
        lst.push_back(i); mark[i] = 1;
        for (int k = 0; k < DEG; ++k) {
            int j = v2o[ADJ[u0][k]];
            if (j >= 0 && !mark[j]) { mark[j] = 1; lst.push_back(j); }
        }
        for (int j : lst) mark[j] = 0;
    }
    return og;
}

struct DynSet {
    std::vector<int> list, pos;
    int sz;
    void init(int M) { list.resize(M); pos.assign(M, -1); sz = 0; }
    inline void insert(int u) { if (pos[u] != -1) return; pos[u] = sz; list[sz++] = u; }
    inline void erase(int u) {
        int p = pos[u]; if (p == -1) return;
        int last = list[--sz]; list[p] = last; pos[last] = p; pos[u] = -1;
    }
};

struct OrbitState {
    const OrbitGraph* og;
    std::vector<uint8_t> inS;
    std::vector<int16_t> cov;
    DynSet sel, cov0, cov1, cov2;
    int total_w;

    void init(const OrbitGraph* og_) {
        og = og_;
        int M = og->M;
        inS.assign(M, 0);
        cov.assign(M, 0);
        sel.init(M); cov0.init(M); cov1.init(M); cov2.init(M);
        total_w = 0;
        for (int i = 0; i < M; ++i) cov0.insert(i);
    }

    inline void add(int u) {
        inS[u] = 1; sel.insert(u); total_w += og->weight[u];
        for (int v : og->oadj[u]) {
            int oldc = cov[v]++;
            if (oldc == 0) { cov0.erase(v); if (v != u) cov1.insert(v); }
            else if (oldc == 1) { if (!inS[v]) cov1.erase(v); cov2.insert(v); }
            else if (oldc == 2) { cov2.erase(v); }
        }
    }

    inline void rem(int u) {
        inS[u] = 0; sel.erase(u); total_w -= og->weight[u];
        for (int v : og->oadj[u]) {
            int newc = --cov[v];
            if (newc == 0) { if (v != u) cov1.erase(v); cov0.insert(v); }
            else if (newc == 1) { cov2.erase(v); if (!inS[v]) cov1.insert(v); }
            else if (newc == 2) { cov2.insert(v); }
        }
    }

    inline void greedy_fill(std::mt19937_64& rng, std::vector<int>& added) {
        while (cov0.sz > 0) {
            int u = cov0.list[rng() % cov0.sz];
            add(u); added.push_back(u);
        }
    }

    std::vector<int> expand_verts() const {
        std::vector<int> out; out.reserve(total_w);
        for (int i = 0; i < sel.sz; ++i) {
            for (int v : og->orbits[sel.list[i]]) out.push_back(v);
        }
        std::sort(out.begin(), out.end());
        return out;
    }
};

static void analyze_and_save(const char* fname, const std::vector<int>& verts, const char* gname, int& out_c1, int& out_c2, int out_H[6]) {
    std::vector<uint8_t> inI(V5, 0), cov(V5, 0);
    std::vector<uint32_t> ow(V5, 0);
    for (int u : verts) {
        inI[u] = 1;
        for (int k = 0; k < DEG; ++k) { int v = ADJ[u][k]; cov[v]++; ow[v] += (uint32_t)u; }
    }
    out_c1 = 0; out_c2 = 0;
    for (int h = 0; h < 6; ++h) out_H[h] = 0;
    for (int u = 0; u < V5; ++u) {
        if (cov[u] == 1 && !inI[u]) {
            out_c1++;
            int b = (int)ow[u], h = 0;
            for (int k = 0; k < 5; ++k) if (COORD[u][k] != COORD[b][k]) h++;
            out_H[h]++;
        } else if (cov[u] == 2) out_c2++;
    }
    FILE* fp = fopen(fname, "w");
    if (fp) {
        fprintf(fp, "# orbitsa %s n=%zu cov1=%d cov2=%d H=(%d,%d,%d,%d,%d)\n%zu\n",
                gname, verts.size(), out_c1, out_c2, out_H[1], out_H[2], out_H[3], out_H[4], out_H[5], verts.size());
        for (int u : verts) fprintf(fp, "%d %d %d %d %d\n", COORD[u][0], COORD[u][1], COORD[u][2], COORD[u][3], COORD[u][4]);
        fclose(fp);
    }
}

int main(int argc, char** argv) {
    double run_seconds = (argc >= 2) ? atof(argv[1]) : 45.0;
    const char* out_dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2/crystals_367";
    init_graph();

    std::vector<OrbitGraph> ogs;
    ogs.push_back(build_orbit_graph("C5", 5, [](std::array<int,5> v){ return std::array<int,5>{v[1],v[2],v[3],v[4],v[0]}; }));
    ogs.push_back(build_orbit_graph("C6", 6, [](std::array<int,5> v){ return std::array<int,5>{v[1],v[2],v[0],v[4],v[3]}; }));
    ogs.push_back(build_orbit_graph("C4", 4, [](std::array<int,5> v){ return std::array<int,5>{v[1],v[2],v[3],v[0],v[4]}; }));
    ogs.push_back(build_orbit_graph("C3", 3, [](std::array<int,5> v){ return std::array<int,5>{v[1],v[2],v[0],v[3],v[4]}; }));

    for (const auto& og : ogs) {
        printf("[OrbitGraph %-4s |G|=%d] M=%d independent orbits\n", og.name.c_str(), og.order, og.M);
    }
    fflush(stdout);

    omp_set_num_threads(32);
    double t0 = omp_get_wtime();
    std::atomic<int64_t> total_steps{0};
    int best_by_g[4] = {0, 0, 0, 0};
    std::set<uint64_t> seen_hashes;
    int saved = 0;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int gi = tid / 8; // 8 cores per symmetry group!
        const OrbitGraph& og = ogs[gi];
        std::mt19937_64 rng(20261205001ULL + 1000003ULL * (uint64_t)tid);
        OrbitState st;
        std::vector<int> rem, add;
        rem.reserve(32); add.reserve(32);
        int64_t loc_steps = 0;

        while (omp_get_wtime() - t0 < run_seconds) {
            st.init(&og);
            add.clear();
            st.greedy_fill(rng, add);
            double cur_E = (double)st.total_w + 0.05 * st.cov1.sz;
            const int STEPS = 300000;
            double T0 = 10.0 * std::pow(1.25, tid % 4);
            double T1 = 0.25;

            for (int step = 0; step < STEPS; ++step) {
                if ((step & 8191) == 0 && omp_get_wtime() - t0 >= run_seconds) break;
                loc_steps++;
                double frac = (double)step / (double)STEPS;
                double T = T0 * std::pow(T1 / T0, frac);

                rem.clear(); add.clear();
                int roll = (int)(rng() % 100);
                if (roll < 35 && st.cov1.sz > 0) {
                    int u = st.cov1.list[rng() % st.cov1.sz];
                    for (int nb : og.oadj[u]) if (st.inS[nb]) { st.rem(nb); rem.push_back(nb); }
                    st.add(u); add.push_back(u);
                    st.greedy_fill(rng, add);
                } else if (roll < 85 && st.cov2.sz > 0) {
                    int u = st.cov2.list[rng() % st.cov2.sz];
                    for (int nb : og.oadj[u]) if (st.inS[nb]) { st.rem(nb); rem.push_back(nb); }
                    st.add(u); add.push_back(u);
                    st.greedy_fill(rng, add);
                } else if (st.sel.sz > 10) {
                    int u = st.sel.list[rng() % st.sel.sz];
                    st.rem(u); rem.push_back(u);
                    if (rng() % 2 == 0 && st.sel.sz > 10) {
                        int v = st.sel.list[rng() % st.sel.sz];
                        st.rem(v); rem.push_back(v);
                    }
                    st.greedy_fill(rng, add);
                }
                if (rem.empty() && add.empty()) continue;

                double new_E = (double)st.total_w + 0.05 * st.cov1.sz;
                if (st.total_w > best_by_g[gi] || st.total_w >= 367) {
                    #pragma omp critical
                    {
                        if (st.total_w > best_by_g[gi] || (st.total_w >= 367 && saved < 60)) {
                            auto vv = st.expand_verts();
                            uint64_t hh = 1469598103934665603ULL;
                            for (int x : vv) { hh ^= (uint64_t)x; hh *= 1099511628211ULL; }
                            if (seen_hashes.find(hh) == seen_hashes.end() && verify_indep(vv)) {
                                bool new_rec = (st.total_w > best_by_g[gi]);
                                if (new_rec) best_by_g[gi] = st.total_w;
                                if (st.total_w >= 367 || new_rec) {
                                    seen_hashes.insert(hh);
                                    int c1 = 0, c2 = 0, H[6] = {0};
                                    char fn[512];
                                    snprintf(fn, sizeof(fn), "%s/orbitsa_%s_%02d_n%d.txt", out_dir, og.name.c_str(), ++saved, st.total_w);
                                    analyze_and_save(fn, vv, og.name.c_str(), c1, c2, H);
                                    if (st.total_w >= 367 || new_rec) {
                                        printf("[%.1fs | %-3s T%02d] alpha=%3d cov1=%2d cov2=%3d H=(%d,%d,%d,%d,%d)%s\n",
                                               omp_get_wtime() - t0, og.name.c_str(), tid, st.total_w, c1, c2,
                                               H[1], H[2], H[3], H[4], H[5],
                                               (st.total_w >= 368) ? " *** JACKPOT 368!! ***" : (st.total_w == 367 ? " *367*" : ""));
                                        fflush(stdout);
                                    }
                                }
                            }
                        }
                    }
                }

                double dE = new_E - cur_E;
                if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / T)) {
                    cur_E = new_E;
                } else {
                    for (auto it = add.rbegin(); it != add.rend(); ++it) st.rem(*it);
                    for (auto it = rem.rbegin(); it != rem.rend(); ++it) st.add(*it);
                }
            }
        }
        total_steps += loc_steps;
    }

    double el = omp_get_wtime() - t0;
    printf("\n=== [c5_orbit_sa DONE in %.1fs | %.2fM orbit steps (%.2fM/s)] ===\n",
           el, total_steps.load() / 1e6, total_steps.load() / (1e6 * el));
    for (int gi = 0; gi < 4; ++gi) printf("  Best %s: alpha=%d\n", ogs[gi].name.c_str(), best_by_g[gi]);
    fflush(stdout);
    return 0;
}
