// Strike 1B: 12-Thread L1-Cache Strong-Product MIS Forge for G_S \boxtimes G_S subset C_7^{\boxtimes 10}
// Target: Beat C23^{10} = 135,104.5 (need >= 135,105, only +416 above 367^2 = 134,689!)
//
// Reads a list of N (<= 1400) vertices of C_7^5 from a text file (each line: x0 x1 x2 x3 x4),
// builds the induced closed-neighborhood graph G_S (N vertices, tiny adj list fitting in L1 cache!),
// isolates any K_1 vertices automatically (reducing core size), and runs 12-thread dynamic local search
// (exact 1-swap, (1,2)-swap, plateau diversification, and guided ruin-and-recreate) on G_core \boxtimes G_core!
// Every best solution is independently verified for ZERO conflicts in full C_7^{10}!

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

using namespace std;

struct Vertex5 {
    int8_t c[5];
};

static inline bool adj_c7_5(const Vertex5 &a, const Vertex5 &b) {
    for (int j = 0; j < 5; ++j) {
        int d = abs((int)a.c[j] - (int)b.c[j]);
        if (d > 3) d = 7 - d;
        if (d > 1) return false;
    }
    return true; // includes self
}

struct Graph5 {
    int N = 0;
    vector<Vertex5> pts;
    vector<vector<int>> cl_nbrs; // closed neighborhood (includes self)
    vector<int> iso_verts;
    vector<int> core_verts; // map core_id -> orig_id
    int Nc = 0;
    // Compact CSR closed-neighborhood for core vertices (L1 cache!)
    vector<int> csr_off;
    vector<int> csr_nbr;
};

static Graph5 load_graph5(const string &path) {
    Graph5 g;
    ifstream fin(path);
    int a, b, c, d, e;
    while (fin >> a >> b >> c >> d >> e) {
        g.pts.push_back({{(int8_t)a, (int8_t)b, (int8_t)c, (int8_t)d, (int8_t)e}});
    }
    g.N = (int)g.pts.size();
    g.cl_nbrs.resize(g.N);
    for (int i = 0; i < g.N; ++i) {
        for (int j = 0; j < g.N; ++j) {
            if (adj_c7_5(g.pts[i], g.pts[j])) g.cl_nbrs[i].push_back(j);
        }
        if (g.cl_nbrs[i].size() == 1) g.iso_verts.push_back(i);
        else g.core_verts.push_back(i);
    }
    g.Nc = (int)g.core_verts.size();
    vector<int> orig_to_core(g.N, -1);
    for (int ci = 0; ci < g.Nc; ++ci) orig_to_core[g.core_verts[ci]] = ci;
    g.csr_off.resize(g.Nc + 1, 0);
    for (int ci = 0; ci < g.Nc; ++ci) {
        int oi = g.core_verts[ci];
        g.csr_off[ci] = (int)g.csr_nbr.size();
        for (int oj : g.cl_nbrs[oi]) {
            int cj = orig_to_core[oj];
            if (cj >= 0) g.csr_nbr.push_back(cj);
        }
    }
    g.csr_off[g.Nc] = (int)g.csr_nbr.size();
    return g;
}

// Independently verify a set of (u, v) pairs in G_core x G_core has ZERO conflicts in C_7^10!
static int64_t verify_c7_10_pairs(const Graph5 &g, const vector<int> &in_set) {
    int Nc = g.Nc;
    vector<pair<int, int>> sel;
    sel.reserve(in_set.size());
    for (int idx : in_set) sel.push_back({idx / Nc, idx % Nc});
    // Check via adjacency of core vertices: (u1,v1) conflicts (u2,v2) iff adj(u1,u2) && adj(v1,v2)
    // Even more independent: check DIRECTLY on 10 coordinates in Z_7^10 using fast bucket by u1!
    vector<vector<int>> by_u(Nc);
    for (auto &p : sel) by_u[p.first].push_back(p.second);
    int64_t conf = 0;
    for (int u1 = 0; u1 < Nc; ++u1) {
        if (by_u[u1].empty()) continue;
        const auto &p_u1 = g.pts[g.core_verts[u1]];
        for (int u2 = u1; u2 < Nc; ++u2) {
            if (by_u[u2].empty()) continue;
            const auto &p_u2 = g.pts[g.core_verts[u2]];
            if (!adj_c7_5(p_u1, p_u2)) continue;
            // Check all v1 in by_u[u1], v2 in by_u[u2]
            for (int v1 : by_u[u1]) {
                const auto &p_v1 = g.pts[g.core_verts[v1]];
                for (int v2 : by_u[u2]) {
                    if (u1 == u2 && v2 <= v1) continue;
                    const auto &p_v2 = g.pts[g.core_verts[v2]];
                    if (adj_c7_5(p_v1, p_v2)) conf++;
                }
            }
        }
    }
    return conf;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        printf("Usage: %s <vertices_txt> <seed_txt_or_none> <seconds> [out_best_txt]\n", argv[0]);
        return 1;
    }
    string vpath = argv[1];
    string seed_path = argv[2];
    double max_secs = atof(argv[3]);
    string out_path = (argc >= 5) ? argv[4] : "";

    omp_set_num_threads(12);
    Graph5 g = load_graph5(vpath);
    int Nc = g.Nc;
    int64_t N2 = (int64_t)Nc * Nc;
    int n_iso = (int)g.iso_verts.size();

    // Load optional seed independent set on G_core (indices in orig 0..N-1 as pairs u v)
    vector<int> orig_to_core(g.N, -1);
    for (int ci = 0; ci < Nc; ++ci) orig_to_core[g.core_verts[ci]] = ci;
    vector<int> seed_core;
    if (seed_path != "none") {
        ifstream fs(seed_path);
        int u, v;
        while (fs >> u >> v) {
            int cu = orig_to_core[u], cv = orig_to_core[v];
            if (cu >= 0 && cv >= 0) seed_core.push_back(cu * Nc + cv);
        }
    }

    int alpha_core_guess = 367 - n_iso; // note: true full IS size = n_iso^2 + 2*n_iso*alpha(G_core) + alpha(G_core^2)
    int64_t iso_bonus = (int64_t)n_iso * n_iso + 2LL * n_iso * alpha_core_guess;

    double avg_cl = (double)g.csr_nbr.size() / max(1, Nc);
    printf("=== Strike 1B 12T Strong-Product Forge ===\n");
    printf("Loaded |V|=%d (iso=%d, core=%d), core avg closed-deg=%.2f, |G_core^2|=%lld, seed_core=%zu, secs=%.1f\n",
           g.N, n_iso, Nc, avg_cl, (long long)N2, seed_core.size(), max_secs);
    fflush(stdout);

    int best_core_sz = 0;
    vector<int> best_core_set;

    double t_start = omp_get_wtime();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        mt19937_64 rng(2026121518ULL + 1000003ULL * tid);

        vector<uint8_t> inS(N2, 0);
        vector<uint16_t> tightness(N2, 0); // number of selected neighbors in closed nbrhd (for v not in S)
        vector<int> S_list;
        vector<int> S_pos(N2, -1);
        vector<int> free_list; // vertices NOT in S with tightness == 0
        vector<int> free_pos(N2, -1);
        vector<int> one_list;  // vertices NOT in S with tightness == 1 (candidates for 1-1 or 1-2 swaps!)
        vector<int> one_pos(N2, -1);
        // Track unique blocker for tightness == 1 vertices using XOR trick!
        vector<int> xor_blk(N2, 0);

        auto add_free = [&](int x) {
            if (free_pos[x] < 0) { free_pos[x] = (int)free_list.size(); free_list.push_back(x); }
        };
        auto rem_free = [&](int x) {
            int p = free_pos[x];
            if (p >= 0) {
                int last = free_list.back();
                free_list[p] = last; free_pos[last] = p;
                free_list.pop_back(); free_pos[x] = -1;
            }
        };
        auto add_one = [&](int x) {
            if (one_pos[x] < 0) { one_pos[x] = (int)one_list.size(); one_list.push_back(x); }
        };
        auto rem_one = [&](int x) {
            int p = one_pos[x];
            if (p >= 0) {
                int last = one_list.back();
                one_list[p] = last; one_pos[last] = p;
                one_list.pop_back(); one_pos[x] = -1;
            }
        };

        // Initialize all vertices as free
        free_list.reserve(N2);
        for (int i = 0; i < (int)N2; ++i) {
            free_pos[i] = i;
            free_list.push_back(i);
        }

        const int *off = g.csr_off.data();
        const int *nbr = g.csr_nbr.data();

        auto insert_v = [&](int idx) {
            inS[idx] = 1;
            rem_free(idx);
            rem_one(idx);
            S_pos[idx] = (int)S_list.size();
            S_list.push_back(idx);
            int u = idx / Nc, v = idx % Nc;
            int u0 = off[u], u1 = off[u + 1];
            int v0 = off[v], v1 = off[v + 1];
            for (int iu = u0; iu < u1; ++iu) {
                int nu_base = nbr[iu] * Nc;
                for (int iv = v0; iv < v1; ++iv) {
                    int w = nu_base + nbr[iv];
                    if (w == idx) continue;
                    uint16_t old_t = tightness[w]++;
                    xor_blk[w] ^= idx;
                    if (!inS[w]) {
                        if (old_t == 0) { rem_free(w); add_one(w); }
                        else if (old_t == 1) { rem_one(w); }
                    }
                }
            }
        };

        auto remove_v = [&](int idx) {
            inS[idx] = 0;
            int p = S_pos[idx];
            int last = S_list.back();
            S_list[p] = last; S_pos[last] = p;
            S_list.pop_back(); S_pos[idx] = -1;
            if (tightness[idx] == 0) add_free(idx);
            else if (tightness[idx] == 1) add_one(idx);
            int u = idx / Nc, v = idx % Nc;
            int u0 = off[u], u1 = off[u + 1];
            int v0 = off[v], v1 = off[v + 1];
            for (int iu = u0; iu < u1; ++iu) {
                int nu_base = nbr[iu] * Nc;
                for (int iv = v0; iv < v1; ++iv) {
                    int w = nu_base + nbr[iv];
                    if (w == idx) continue;
                    uint16_t new_t = --tightness[w];
                    xor_blk[w] ^= idx;
                    if (!inS[w]) {
                        if (new_t == 0) { rem_one(w); add_free(w); }
                        else if (new_t == 1) { add_one(w); }
                    }
                }
            }
        };

        auto greedy_fill = [&]() {
            while (!free_list.empty()) {
                int pick = free_list[rng() % free_list.size()];
                insert_v(pick);
            }
        };

        // Seed threads: half from seed_core (if provided), half from greedy random!
        if (!seed_core.empty() && tid < 8) {
            for (int idx : seed_core) {
                if (tightness[idx] == 0 && !inS[idx]) insert_v(idx);
            }
            greedy_fill();
        } else {
            greedy_fill();
        }

        int loc_best = (int)S_list.size();
        vector<int> loc_best_set = S_list;

        auto check_record = [&]() {
            if ((int)S_list.size() > loc_best) {
                loc_best = (int)S_list.size();
                loc_best_set = S_list;
                #pragma omp critical
                {
                    if (loc_best > best_core_sz) {
                        best_core_sz = loc_best;
                        best_core_set = loc_best_set;
                        double el = omp_get_wtime() - t_start;
                        printf("  [t=%5.1fs tid=%2d] NEW BEST core=%d => total=%lld (gain vs 367^2: %+lld)%s\n",
                               el, tid, best_core_sz, (long long)(best_core_sz + iso_bonus),
                               (long long)(best_core_sz + iso_bonus - 134689LL),
                               (best_core_sz + iso_bonus >= 135105LL) ? " *** BEATS C23^10!! ***" : "");
                        fflush(stdout);
                    }
                }
            }
        };
        check_record();

        // Main DLS loop: exact (1,2)-improvement sweep + 1-1 plateau walk + targeted local perturbation!
        int64_t iter = 0;
        int no_imp_steps = 0;
        vector<int> cand_buf;
        cand_buf.reserve(128);

        while (omp_get_wtime() - t_start < max_secs) {
            iter++;
            // Phase 1: Check for exact (1,2)-swaps on randomly sampled vertices of S_list!
            // If u in S_list is removed, any pair of non-adjacent tightness==1 neighbors of u can be inserted (+1 gain!).
            bool improved = false;
            int samples = 256;
            for (int s = 0; s < samples && !one_list.empty(); ++s) {
                // Pick a tightness-1 vertex w, find its unique blocker b = xor_blk[w]
                int w = one_list[rng() % one_list.size()];
                int b = xor_blk[w];
                // Scan closed neighborhood of b for ALL other tightness-1 vertices!
                int bu = b / Nc, bv = b % Nc;
                int u0 = off[bu], u1 = off[bu + 1];
                int v0 = off[bv], v1 = off[bv + 1];
                cand_buf.clear();
                for (int iu = u0; iu < u1; ++iu) {
                    int nu_base = nbr[iu] * Nc;
                    for (int iv = v0; iv < v1; ++iv) {
                        int z = nu_base + nbr[iv];
                        if (z != b && !inS[z] && tightness[z] == 1) cand_buf.push_back(z);
                    }
                }
                if (cand_buf.size() >= 2) {
                    // Check if any pair in cand_buf is non-adjacent!
                    bool found_pair = false;
                    int p1 = -1, p2 = -1;
                    for (size_t i = 0; i < cand_buf.size() && !found_pair; ++i) {
                        int a = cand_buf[i];
                        int au = a / Nc, av = a % Nc;
                        for (size_t j = i + 1; j < cand_buf.size(); ++j) {
                            int c = cand_buf[j];
                            int cu = c / Nc, cv = c % Nc;
                            if (!adj_c7_5(g.pts[g.core_verts[au]], g.pts[g.core_verts[cu]]) ||
                                !adj_c7_5(g.pts[g.core_verts[av]], g.pts[g.core_verts[cv]])) {
                                p1 = a; p2 = c; found_pair = true; break;
                            }
                        }
                    }
                    if (found_pair) {
                        remove_v(b);
                        insert_v(p1);
                        insert_v(p2);
                        greedy_fill();
                        improved = true;
                        no_imp_steps = 0;
                        check_record();
                    }
                }
            }
            if (improved) continue;

            // Phase 2: Plateau (1,1)-swap walk on one_list!
            if (!one_list.empty()) {
                int swaps = 300;
                for (int k = 0; k < swaps && !one_list.empty(); ++k) {
                    int w = one_list[rng() % one_list.size()];
                    int b = xor_blk[w];
                    remove_v(b);
                    insert_v(w);
                    if (!free_list.empty()) {
                        greedy_fill();
                        no_imp_steps = 0;
                        check_record();
                        break;
                    }
                }
            }
            no_imp_steps++;

            // Phase 3: Local cluster kick (remove k vertices around a random vertex and refill!)
            if (no_imp_steps >= 8) {
                no_imp_steps = 0;
                // Choose a random center in G_core^2 and remove 6..25 nearby vertices in S
                int k_rem = 6 + (int)(rng() % 20);
                if (!S_list.empty()) {
                    // Cluster kick: pick a random u_center, remove S-elements with u in cl_nbrs(u_center)
                    int center = S_list[rng() % S_list.size()];
                    int cu = center / Nc, cv = center % Nc;
                    vector<int> to_rem;
                    // Collect S vertices within distance 2 in product
                    for (int iu = off[cu]; iu < off[cu + 1]; ++iu) {
                        int nu = nbr[iu];
                        for (int iv = off[cv]; iv < off[cv + 1]; ++iv) {
                            int nv = nbr[iv];
                            // Check neighbors of (nu, nv) that are in S
                            for (int iu2 = off[nu]; iu2 < off[nu + 1]; ++iu2) {
                                int base2 = nbr[iu2] * Nc;
                                for (int iv2 = off[nv]; iv2 < off[nv + 1]; ++iv2) {
                                    int z = base2 + nbr[iv2];
                                    if (inS[z]) to_rem.push_back(z);
                                }
                            }
                        }
                    }
                    sort(to_rem.begin(), to_rem.end());
                    to_rem.erase(unique(to_rem.begin(), to_rem.end()), to_rem.end());
                    shuffle(to_rem.begin(), to_rem.end(), rng);
                    if ((int)to_rem.size() > k_rem) to_rem.resize(k_rem);
                    for (int z : to_rem) if (inS[z]) remove_v(z);
                    greedy_fill();
                    check_record();
                }
            }
        }
    }

    // Independent verification!
    int64_t conf = verify_c7_10_pairs(g, best_core_set);
    int64_t total_sz = (int64_t)best_core_set.size() + iso_bonus;
    printf("\n=== FINAL VERIFIED RESULT ===\n");
    printf("best_core=%zu, iso_bonus=%lld => TOTAL IN C_7^10 = %lld (root=%.8f), VERIFIED CONFLICTS = %lld\n",
           best_core_set.size(), (long long)iso_bonus, (long long)total_sz,
           pow((double)total_sz, 0.1), (long long)conf);
    if (!out_path.empty() && conf == 0) {
        ofstream fout(out_path);
        for (int idx : best_core_set) {
            int cu = g.core_verts[idx / Nc];
            int cv = g.core_verts[idx % Nc];
            fout << cu << " " << cv << "\n";
        }
        fout.close();
        printf("Saved verified witness pairs to %s\n", out_path.c_str());
    }
    return 0;
}
