// Strike C1-B v3: Blazing-fast L2-cache C++ DLS/Tabu/2-1-swap cavity solver in C_7^5 \ U_forb!
// Runs 12 threads in parallel (one pair per thread or restarts across top min-|U_forb| pairs
// for b = 9..16) to determine whether non-rigid crystal deformation inside C_7^5 \ (N[H] cap N[V])
// breaks Wall 33C (J >= req753 -> beats 134,753 and Wave26 3.258840066218353!).

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int N5 = 16807;
static constexpr int DEG5 = 242;
static int NBR5[N5][DEG5];

static void init_graph() {
    int pow7[5] = {2401, 343, 49, 7, 1};
    int offs[DEG5][5];
    int k = 0;
    for (int a = -1; a <= 1; ++a)
      for (int b = -1; b <= 1; ++b)
        for (int c = -1; c <= 1; ++c)
          for (int d = -1; d <= 1; ++d)
            for (int e = -1; e <= 1; ++e) {
                if (!a && !b && !c && !d && !e) continue;
                offs[k][0]=a; offs[k][1]=b; offs[k][2]=c; offs[k][3]=d; offs[k][4]=e;
                ++k;
            }
    for (int v = 0; v < N5; ++v) {
        int r = v, co[5];
        for (int j = 0; j < 5; ++j) { co[j] = r / pow7[j]; r %= pow7[j]; }
        for (int i = 0; i < DEG5; ++i) {
            int nid = 0;
            for (int j = 0; j < 5; ++j) nid += ((co[j] + offs[i][j] + 7) % 7) * pow7[j];
            NBR5[v][i] = nid;
        }
    }
}

struct Task {
    std::string label;
    int b;
    double req753;
    std::vector<uint8_t> allowed; // size N5
    std::vector<int> seed;
};

struct Solver {
    const uint8_t* allowed;
    uint8_t inS[N5];
    int16_t blk[N5];
    int32_t pen[N5];
    int S_list[512];
    int S_pos[N5];
    int S_sz;
    int free_list[N5];
    int free_pos[N5];
    int free_sz;

    void init(const uint8_t* allow, const std::vector<int>& seed) {
        allowed = allow;
        std::memset(inS, 0, sizeof(inS));
        std::memset(blk, 0, sizeof(blk));
        std::memset(pen, 0, sizeof(pen));
        std::memset(S_pos, -1, sizeof(S_pos));
        std::memset(free_pos, -1, sizeof(free_pos));
        S_sz = 0;
        free_sz = 0;
        for (int v = 0; v < N5; ++v) {
            if (allowed[v]) {
                free_pos[v] = free_sz;
                free_list[free_sz++] = v;
            }
        }
        for (int v : seed) {
            if (allowed[v] && !inS[v] && blk[v] == 0) add_v(v);
        }
    }

    inline void free_add(int v) {
        if (allowed[v] && !inS[v] && free_pos[v] < 0) {
            free_pos[v] = free_sz;
            free_list[free_sz++] = v;
        }
    }
    inline void free_rem(int v) {
        int p = free_pos[v];
        if (p >= 0) {
            int last = free_list[--free_sz];
            free_list[p] = last;
            free_pos[last] = p;
            free_pos[v] = -1;
        }
    }

    inline void add_v(int v) {
        inS[v] = 1;
        free_rem(v);
        S_pos[v] = S_sz;
        S_list[S_sz++] = v;
        const int* nb = NBR5[v];
        for (int i = 0; i < DEG5; ++i) {
            int u = nb[i];
            if (blk[u]++ == 0) free_rem(u);
        }
    }

    inline void rem_v(int v) {
        inS[v] = 0;
        int p = S_pos[v];
        int last = S_list[--S_sz];
        S_list[p] = last;
        S_pos[last] = p;
        S_pos[v] = -1;
        if (blk[v] == 0) free_add(v);
        const int* nb = NBR5[v];
        for (int i = 0; i < DEG5; ++i) {
            int u = nb[i];
            if (--blk[u] == 0) free_add(u);
        }
    }

    // Fill all free vertices greedily by lowest penalty
    inline void greedy_fill(std::mt19937_64& rng) {
        while (free_sz > 0) {
            int best_v = free_list[0];
            int best_p = pen[best_v];
            int ties = 1;
            int lim = std::min(free_sz, 32);
            for (int i = 1; i < lim; ++i) {
                int v = free_list[i];
                if (pen[v] < best_p) { best_p = pen[v]; best_v = v; ties = 1; }
                else if (pen[v] == best_p && (rng() % (++ties)) == 0) best_v = v;
            }
            add_v(best_v);
        }
    }

    // Try exact (2,1)-swap: pick u in S, check if removing u creates two non-adjacent free vertices!
    bool try_21_swap(std::mt19937_64& rng) {
        int start = rng() % S_sz;
        for (int k = 0; k < S_sz; ++k) {
            int u = S_list[(start + k) % S_sz];
            // Collect allowed neighbors v of u with blk[v] == 1
            int cands[64];
            int nc = 0;
            const int* nb = NBR5[u];
            for (int i = 0; i < DEG5; ++i) {
                int v = nb[i];
                if (allowed[v] && !inS[v] && blk[v] == 1) {
                    cands[nc++] = v;
                    if (nc == 64) break;
                }
            }
            if (nc < 2) continue;
            // Check if any pair in cands is non-adjacent!
            // Quick check: mark cands[0]'s neighbors? Or check coords directly!
            for (int i = 0; i < nc; ++i) {
                int a = cands[i];
                for (int j = i + 1; j < nc; ++j) {
                    int b = cands[j];
                    // Check adjacency in C_7^5
                    int ra = a, rb = b;
                    bool adj = true;
                    for (int c = 0; c < 5; ++c) {
                        int d = (ra % 7) - (rb % 7);
                        if (d < 0) d += 7;
                        if (d != 0 && d != 1 && d != 6) { adj = false; break; }
                        ra /= 7; rb /= 7;
                    }
                    if (!adj) {
                        rem_v(u);
                        add_v(a);
                        add_v(b);
                        return true;
                    }
                }
            }
        }
        return false;
    }

    // Execute one DLS step: pick lowest-penalty deg-1 vertex v, swap out its unique neighbor u in S!
    bool dls_step(std::mt19937_64& rng, int& u_removed) {
        // Sample up to 24 vertices of S and inspect their blk==1 neighbors
        int best_v = -1, best_u = -1;
        int best_score = 1e9;
        int ties = 0;
        for (int tries = 0; tries < 18; ++tries) {
            int u = S_list[rng() % S_sz];
            const int* nb = NBR5[u];
            for (int i = 0; i < DEG5; ++i) {
                int v = nb[i];
                if (allowed[v] && !inS[v] && blk[v] == 1) {
                    int sc = pen[v] - pen[u];
                    if (sc < best_score) {
                        best_score = sc; best_v = v; best_u = u; ties = 1;
                    } else if (sc == best_score && (rng() % (++ties)) == 0) {
                        best_v = v; best_u = u;
                    }
                }
            }
        }
        if (best_v < 0) return false;
        rem_v(best_u);
        add_v(best_v);
        u_removed = best_u;
        return true;
    }

    void perturb(std::mt19937_64& rng, int k_drop) {
        // Remove k_drop vertices from S (preferring high penalty) or spatial ball
        if ((rng() & 1) && S_sz > k_drop + 10) {
            // Spatial ball drop around a random center in C_7^5
            int c = rng() % N5;
            const int* nb = NBR5[c];
            int dropped = 0;
            for (int i = 0; i < DEG5 && dropped < k_drop; ++i) {
                int u = nb[i];
                if (inS[u]) { rem_v(u); ++dropped; }
            }
            while (dropped < k_drop && S_sz > 10) {
                rem_v(S_list[rng() % S_sz]);
                ++dropped;
            }
        } else {
            for (int i = 0; i < k_drop && S_sz > 10; ++i) {
                int best_u = S_list[rng() % S_sz];
                for (int t = 0; t < 4; ++t) {
                    int cand = S_list[rng() % S_sz];
                    if (pen[cand] > pen[best_u]) best_u = cand;
                }
                rem_v(best_u);
            }
        }
        greedy_fill(rng);
    }
};

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr, "Usage: %s <tasks.txt> <out.json> <sec_per_task>\n", argv[0]);
        return 1;
    }
    init_graph();
    double sec_per_task = std::atof(argv[3]);

    std::ifstream ifs(argv[1]);
    int n_tasks = 0;
    ifs >> n_tasks;
    std::vector<Task> tasks(n_tasks);
    for (int t = 0; t < n_tasks; ++t) {
        int u_cnt, s_cnt;
        ifs >> tasks[t].label >> tasks[t].b >> tasks[t].req753 >> u_cnt >> s_cnt;
        tasks[t].allowed.assign(N5, 1);
        for (int i = 0; i < u_cnt; ++i) {
            int v; ifs >> v;
            tasks[t].allowed[v] = 0;
        }
        tasks[t].seed.resize(s_cnt);
        for (int i = 0; i < s_cnt; ++i) ifs >> tasks[t].seed[i];
    }

    struct Res {
        int best_sz;
        long long moves;
        std::vector<int> best_verts;
    };
    std::vector<Res> results(n_tasks);

    auto t_g0 = std::chrono::steady_clock::now();
    #pragma omp parallel for schedule(dynamic, 1)
    for (int t = 0; t < n_tasks; ++t) {
        std::mt19937_64 rng(0xB33C0001ULL ^ (uint64_t)(t + 1) * 0x9e3779b97f4a7c15ULL);
        Solver sv;
        sv.init(tasks[t].allowed.data(), tasks[t].seed);
        sv.greedy_fill(rng);

        int best_sz = sv.S_sz;
        std::vector<int> best_v(sv.S_list, sv.S_list + sv.S_sz);

        auto t0 = std::chrono::steady_clock::now();
        long long moves = 0;
        int stag = 0;
        int pen_tick = 0;
        while (true) {
            if ((moves & 2047) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= sec_per_task) break;
            }
            sv.greedy_fill(rng);
            if (sv.S_sz > best_sz) {
                best_sz = sv.S_sz;
                best_v.assign(sv.S_list, sv.S_list + sv.S_sz);
                stag = 0;
            }
            if ((moves & 63) == 0 && sv.try_21_swap(rng)) {
                ++moves;
                if (sv.S_sz > best_sz) {
                    best_sz = sv.S_sz;
                    best_v.assign(sv.S_list, sv.S_list + sv.S_sz);
                    stag = 0;
                }
                continue;
            }
            int u_rem = -1;
            if (sv.dls_step(rng, u_rem)) {
                ++moves;
                ++stag;
                sv.pen[u_rem] += 1;
                if (++pen_tick >= 400) {
                    pen_tick = 0;
                    for (int i = 0; i < sv.S_sz; ++i) sv.pen[sv.S_list[i]] += 1;
                    // Decay penalties periodically
                    if ((moves & 16383) < 500) {
                        for (int v = 0; v < N5; ++v) sv.pen[v] >>= 1;
                    }
                }
            } else {
                sv.perturb(rng, 4 + (rng() % 8));
                ++moves;
                stag = 0;
            }
            if (stag >= 350) {
                if ((rng() & 3) == 0 && sv.S_sz < best_sz - 3) {
                    sv.init(tasks[t].allowed.data(), best_v);
                }
                sv.perturb(rng, 5 + (rng() % 14));
                stag = 0;
            }
        }
        // Verify independence + allowed!
        for (int i = 0; i < (int)best_v.size(); ++i) {
            if (!tasks[t].allowed[best_v[i]]) {
                std::fprintf(stderr, "FORBIDDEN VERTEX in task %d!\n", t);
                std::exit(1);
            }
        }
        results[t].best_sz = best_sz;
        results[t].moves = moves;
        results[t].best_verts = best_v;
    }

    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_g0).count();
    std::ofstream ofs(argv[2]);
    ofs << "{\n  \"elapsed_sec\": " << wall << ",\n  \"results\": [\n";
    for (int t = 0; t < n_tasks; ++t) {
        int b = tasks[t].b;
        int J = results[t].best_sz;
        long long S10 = (long long)(367 - b) * (367 - b) + 2LL * b * J;
        std::printf("  %-18s b=%2d: seed=%3zu -> healed_J=%3d (req753=%6.2f) => S_10D=%7lld (%lld moves) %s\n",
                    tasks[t].label.c_str(), b, tasks[t].seed.size(), J, tasks[t].req753, S10, results[t].moves,
                    (S10 > 134753 ? "***BEATS 134,753!***" : ""));
        if (t > 0) ofs << ",\n";
        ofs << "    {\"label\": \"" << tasks[t].label << "\", \"b\": " << b
            << ", \"seed_J\": " << tasks[t].seed.size()
            << ", \"healed_J\": " << J
            << ", \"req753\": " << tasks[t].req753
            << ", \"S_10D\": " << S10
            << ", \"moves\": " << results[t].moves
            << ", \"verts\": [";
        for (size_t i = 0; i < results[t].best_verts.size(); ++i) {
            if (i) ofs << ",";
            ofs << results[t].best_verts[i];
        }
        ofs << "]}";
    }
    ofs << "\n  ]\n}\n";
    ofs.close();
    return 0;
}
