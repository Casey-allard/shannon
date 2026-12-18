// Stage 5 Track 1C — TURBO O(243) 367-Crystal & High-Port / High-Hamming Hunter (32 cores)
// Directly explores the full 367-vertex (and 368-jackpot!) independent-set landscape of C_7^5!
// Uses exact O(1) owner_sum[v] trick to know the UNIQUE owner and exact Hamming distance H in {1..5}
// of EVERY cov==1 port vertex at EVERY step (~4-6M O(243) steps/sec across 32 cores!).
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <set>
#include <vector>
#include <omp.h>

static constexpr int V5 = 16807;
static constexpr int DEG = 243;

static uint16_t ADJ[V5][DEG];
static uint8_t COORD[V5][5];

static inline int enc5(int c0, int c1, int c2, int c3, int c4) {
    return (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
}

static inline int hamming5(int u, int v) {
    int h = 0;
    for (int k = 0; k < 5; ++k) if (COORD[u][k] != COORD[v][k]) h++;
    return h;
}

static void init_graph() {
    for (int u = 0; u < V5; ++u) {
        int x = u;
        for (int j = 4; j >= 0; --j) { COORD[u][j] = (uint8_t)(x % 7); x /= 7; }
    }
    for (int u = 0; u < V5; ++u) {
        int idx = 0;
        for (int d0 = -1; d0 <= 1; ++d0) {
            int c0 = (COORD[u][0] + d0 + 7) % 7;
            for (int d1 = -1; d1 <= 1; ++d1) {
                int c1 = (COORD[u][1] + d1 + 7) % 7;
                for (int d2 = -1; d2 <= 1; ++d2) {
                    int c2 = (COORD[u][2] + d2 + 7) % 7;
                    for (int d3 = -1; d3 <= 1; ++d3) {
                        int c3 = (COORD[u][3] + d3 + 7) % 7;
                        for (int d4 = -1; d4 <= 1; ++d4) {
                            int c4 = (COORD[u][4] + d4 + 7) % 7;
                            ADJ[u][idx++] = (uint16_t)enc5(c0, c1, c2, c3, c4);
                        }
                    }
                }
            }
        }
    }
}

static bool verify_indep(const std::vector<int>& verts) {
    for (size_t i = 0; i < verts.size(); ++i) {
        int u = verts[i];
        for (size_t j = i + 1; j < verts.size(); ++j) {
            int v = verts[j];
            if (u == v) return false;
            bool adj = true;
            for (int k = 0; k < 5; ++k) {
                int d = std::abs((int)COORD[u][k] - (int)COORD[v][k]);
                if (d > 1 && d < 6) { adj = false; break; }
            }
            if (adj) return false;
        }
    }
    return true;
}

struct FastSet {
    uint16_t list[V5];
    int16_t pos[V5];
    int sz;
    void clear() { sz = 0; std::memset(pos, -1, sizeof(pos)); }
    inline void insert(int u) {
        if (pos[u] != -1) return;
        pos[u] = (int16_t)sz; list[sz++] = (uint16_t)u;
    }
    inline void erase(int u) {
        int p = pos[u]; if (p == -1) return;
        int last = list[--sz];
        list[p] = (uint16_t)last; pos[last] = (int16_t)p; pos[u] = -1;
    }
};

// Exact O(243) single independent set with O(1) cov1 Hamming histogram!
struct CrystalState {
    uint8_t inI[V5];
    uint8_t cov[V5];
    uint32_t owner_sum[V5]; // exact sum of neighbors in I -> when cov[v]==1 & !inI[v], owner = owner_sum[v]!
    FastSet verts, cov0, cov1, cov2;
    int hcnt[6]; // exact count of cov1 vertices at Hamming distance H in {1..5} from their unique owner!

    void clear() {
        std::memset(inI, 0, sizeof(inI));
        std::memset(cov, 0, sizeof(cov));
        std::memset(owner_sum, 0, sizeof(owner_sum));
        std::memset(hcnt, 0, sizeof(hcnt));
        verts.clear(); cov0.clear(); cov1.clear(); cov2.clear();
        for (int u = 0; u < V5; ++u) cov0.insert(u);
    }

    inline void add(int u) {
        inI[u] = 1;
        verts.insert(u);
        const uint16_t* nbs = ADJ[u];
        for (int k = 0; k < DEG; ++k) {
            int v = nbs[k];
            uint8_t oldc = cov[v]++;
            uint32_t old_os = owner_sum[v];
            owner_sum[v] = old_os + (uint32_t)u;
            if (oldc == 0) {
                cov0.erase(v);
                if (v != u) {
                    cov1.insert(v);
                    hcnt[hamming5(v, u)]++;
                }
            } else if (oldc == 1) {
                if (!inI[v]) {
                    cov1.erase(v);
                    hcnt[hamming5(v, (int)old_os)]--;
                }
                cov2.insert(v);
            } else if (oldc == 2) {
                cov2.erase(v);
            }
        }
    }

    inline void rem(int u) {
        inI[u] = 0;
        verts.erase(u);
        const uint16_t* nbs = ADJ[u];
        for (int k = 0; k < DEG; ++k) {
            int v = nbs[k];
            uint8_t newc = --cov[v];
            uint32_t new_os = owner_sum[v] - (uint32_t)u;
            owner_sum[v] = new_os;
            if (newc == 0) {
                if (v != u) {
                    cov1.erase(v);
                    hcnt[hamming5(v, u)]--;
                }
                cov0.insert(v);
            } else if (newc == 1) {
                cov2.erase(v);
                if (!inI[v]) {
                    cov1.insert(v);
                    hcnt[hamming5(v, (int)new_os)]++;
                }
            } else if (newc == 2) {
                cov2.insert(v);
            }
        }
    }

    inline void greedy_fill(std::mt19937_64& rng, std::vector<int>& added) {
        while (cov0.sz > 0) {
            int u = cov0.list[rng() % cov0.sz];
            add(u); added.push_back(u);
        }
    }

    std::vector<int> get_verts() const {
        std::vector<int> v; v.reserve(verts.sz);
        for (int i = 0; i < verts.sz; ++i) v.push_back(verts.list[i]);
        std::sort(v.begin(), v.end());
        return v;
    }

    uint64_t sig_hash() const {
        // Quick invariant signature (not canon under Aut, just dedup identical sets)
        uint64_t h = 1469598103934665603ULL;
        auto v = get_verts();
        for (int x : v) { h ^= (uint64_t)x; h *= 1099511628211ULL; }
        return h;
    }
};

static void save_crystal(const char* fname, const std::vector<int>& v, const CrystalState& st, const char* tag) {
    FILE* fp = fopen(fname, "w");
    if (!fp) return;
    fprintf(fp, "# %s n=%zu cov1=%d cov2=%d H=(%d,%d,%d,%d,%d)\n",
            tag, v.size(), st.cov1.sz, st.cov2.sz,
            st.hcnt[1], st.hcnt[2], st.hcnt[3], st.hcnt[4], st.hcnt[5]);
    fprintf(fp, "%zu\n", v.size());
    for (int u : v) fprintf(fp, "%d %d %d %d %d\n", COORD[u][0], COORD[u][1], COORD[u][2], COORD[u][3], COORD[u][4]);
    fclose(fp);
}

int main(int argc, char** argv) {
    const char* seed_path = (argc >= 2) ? argv[1] : "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2/seed_data.txt";
    double run_seconds = (argc >= 3) ? atof(argv[2]) : 60.0;
    const char* out_dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2/crystals_367";

    init_graph();
    FILE* fp = fopen(seed_path, "r");
    if (!fp) { perror("seed_data.txt"); return 1; }
    std::vector<int> seed_sets[5];
    for (int s = 0; s < 5; ++s) {
        int n = 0; if (fscanf(fp, "%d", &n) != 1) return 1;
        seed_sets[s].resize(n);
        for (int i = 0; i < n; ++i) {
            int c[5]; if (fscanf(fp, "%d %d %d %d %d", &c[0], &c[1], &c[2], &c[3], &c[4]) != 5) return 1;
            seed_sets[s][i] = enc5(c[0], c[1], c[2], c[3], c[4]);
        }
    }
    fclose(fp);

    std::vector<int> I_orig = seed_sets[0];
    for (int u : seed_sets[1]) I_orig.push_back(u);
    std::vector<int> X_tandon = seed_sets[4];

    // Calib check
    {
        CrystalState st; st.clear();
        for (int u : X_tandon) st.add(u);
        printf("[Calib X_tandon] n=%d cov1=%d cov2=%d H=(%d,%d,%d,%d,%d)\n",
               st.verts.sz, st.cov1.sz, st.cov2.sz, st.hcnt[1], st.hcnt[2], st.hcnt[3], st.hcnt[4], st.hcnt[5]);
        st.clear();
        for (int u : I_orig) st.add(u);
        printf("[Calib I_orig  ] n=%d cov1=%d cov2=%d H=(%d,%d,%d,%d,%d)\n",
               st.verts.sz, st.cov1.sz, st.cov2.sz, st.hcnt[1], st.hcnt[2], st.hcnt[3], st.hcnt[4], st.hcnt[5]);
        fflush(stdout);
    }

    omp_set_num_threads(32);
    double t0 = omp_get_wtime();
    std::atomic<int64_t> total_steps{0};
    int best_n = 367;
    int best_cov1_367 = 10;
    int best_h3_367 = 0;
    int best_cov2_367 = 260;
    int saved_count = 0;
    std::set<std::tuple<int,int,int,int,int,int>> seen_profiles;
    std::set<uint64_t> seen_hashes;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(314159265358979ULL + 1000003ULL * (uint64_t)tid);
        CrystalState st;
        std::vector<int> rem, add;
        rem.reserve(32); add.reserve(32);

        // Roles:
        //   0..9:   Deep-melt + Max cov1 on 367 (hunting b = 12, 14, 16, 20+!)
        //   10..17: Max HIGH-HAMMING cov1 (H >= 3, 4, 5 -> tiny shadow 32..72!)
        //   18..23: Pure random-start crystal discovery (fresh basins outside B_5 + hunting 368!)
        //   24..31: Max softness (cov1 + cov2) + basin hopping from deep melts (40..100 vertex melts!)
        int role = (tid < 10) ? 0 : (tid < 18) ? 1 : (tid < 24) ? 2 : 3;

        auto eval_E = [&](double frac) -> double {
            int n = st.verts.sz;
            // Strong drive to 367 (and 368!), with gentle annealing so 367 -> 366 -> 365 melts happen freely!
            double sz_term = 500.0 * n;
            int h3p = st.hcnt[3] + 2 * st.hcnt[4] + 3 * st.hcnt[5];
            if (role == 0) {
                return sz_term + 22.0 * st.cov1.sz + 8.0 * h3p + 0.15 * st.cov2.sz;
            } else if (role == 1) {
                return sz_term + 12.0 * st.cov1.sz + 45.0 * h3p + 0.25 * st.cov2.sz;
            } else if (role == 2) {
                return sz_term + 8.0 * st.cov1.sz + 15.0 * h3p + 0.4 * st.cov2.sz;
            } else {
                return sz_term + 18.0 * st.cov1.sz + 12.0 * h3p + 0.8 * st.cov2.sz;
            }
        };

        int restart = 0;
        int64_t loc_steps = 0;
        while (omp_get_wtime() - t0 < run_seconds) {
            st.clear();
            if (role == 2) {
                // Pure scratch random greedy start!
                add.clear();
                st.greedy_fill(rng, add);
            } else {
                const auto& base = ((tid + restart) % 2 == 0) ? X_tandon : I_orig;
                for (int u : base) st.add(u);
                // Deep localized or global melt to jump into brand-new 367 basins!
                int n_melt = (role == 3) ? (25 + (int)(rng() % 55)) : (8 + (int)(rng() % 30));
                if (rng() % 2 == 0) {
                    // Localized sphere melt
                    int ctr = rng() % V5;
                    std::vector<std::pair<int,int>> near;
                    for (int i = 0; i < st.verts.sz; ++i) {
                        int u = st.verts.list[i];
                        int d2 = 0;
                        for (int k = 0; k < 5; ++k) {
                            int d = std::abs((int)COORD[u][k] - (int)COORD[ctr][k]);
                            d = std::min(d, 7 - d); d2 += d * d;
                        }
                        near.push_back({d2, u});
                    }
                    std::sort(near.begin(), near.end());
                    for (int i = 0; i < std::min<int>(n_melt, (int)near.size()); ++i) st.rem(near[i].second);
                } else {
                    for (int i = 0; i < n_melt && st.verts.sz > 250; ++i) {
                        st.rem(st.verts.list[rng() % st.verts.sz]);
                    }
                }
                add.clear();
                st.greedy_fill(rng, add);
            }
            restart++;

            double cur_E = eval_E(0.0);
            const int STEPS = (role == 2) ? 600000 : 350000;
            double T0 = (role == 2) ? 900.0 : (650.0 * std::pow(1.25, tid % 4));
            double T1 = 8.0;

            for (int step = 0; step < STEPS; ++step) {
                if ((step & 8191) == 0 && omp_get_wtime() - t0 >= run_seconds) break;
                loc_steps++;
                double frac = (double)step / (double)STEPS;
                double T = T0 * std::pow(T1 / T0, frac);

                rem.clear(); add.clear();
                int roll = (int)(rng() % 100);
                if (roll < 35 && st.cov1.sz > 0) {
                    int u = st.cov1.list[rng() % st.cov1.sz];
                    for (int k = 0; k < DEG; ++k) { int nb = ADJ[u][k]; if (st.inI[nb]) { st.rem(nb); rem.push_back(nb); } }
                    st.add(u); add.push_back(u);
                    st.greedy_fill(rng, add);
                } else if (roll < 85 && st.cov2.sz > 0) {
                    int u = st.cov2.list[rng() % st.cov2.sz];
                    for (int k = 0; k < DEG; ++k) { int nb = ADJ[u][k]; if (st.inI[nb]) { st.rem(nb); rem.push_back(nb); } }
                    st.add(u); add.push_back(u);
                    st.greedy_fill(rng, add);
                } else if (st.verts.sz > 300) {
                    // Localized 2..3 vertex melt
                    int u = st.verts.list[rng() % st.verts.sz];
                    st.rem(u); rem.push_back(u);
                    int extra = 1 + (int)(rng() % 2);
                    for (int e = 0; e < extra; ++e) {
                        for (int tries = 0; tries < 20; ++tries) {
                            int v = ADJ[ADJ[u][rng() % DEG]][rng() % DEG];
                            if (st.inI[v]) { st.rem(v); rem.push_back(v); break; }
                        }
                    }
                    st.greedy_fill(rng, add);
                }
                if (rem.empty() && add.empty()) continue;

                // Record check on |I| >= 367!
                if (st.verts.sz >= 367) {
                    int n = st.verts.sz;
                    int c1 = st.cov1.sz;
                    int h3p = st.hcnt[3] + st.hcnt[4] + st.hcnt[5];
                    bool interesting = (n >= 368) || (c1 >= 11) || (h3p >= 1) || (st.cov2.sz >= 275);
                    if (interesting) {
                        #pragma omp critical
                        {
                            auto prof = std::make_tuple(n, c1, st.hcnt[1], st.hcnt[2], st.hcnt[3] + st.hcnt[4] + st.hcnt[5], st.cov2.sz / 10);
                            bool new_best = (n > best_n) || (n == 367 && (c1 > best_cov1_367 || h3p > best_h3_367 || st.cov2.sz > best_cov2_367));
                            if (new_best || (seen_profiles.find(prof) == seen_profiles.end() && saved_count < 120)) {
                                auto vv = st.get_verts();
                                uint64_t hh = st.sig_hash();
                                if (seen_hashes.find(hh) == seen_hashes.end() && verify_indep(vv)) {
                                    seen_hashes.insert(hh);
                                    seen_profiles.insert(prof);
                                    if (n > best_n) best_n = n;
                                    if (n == 367 && c1 > best_cov1_367) best_cov1_367 = c1;
                                    if (n == 367 && h3p > best_h3_367) best_h3_367 = h3p;
                                    if (n == 367 && st.cov2.sz > best_cov2_367) best_cov2_367 = st.cov2.sz;
                                    saved_count++;
                                    char fn[512];
                                    snprintf(fn, sizeof(fn), "%s/cr_%03d_n%d_c1_%02d_h3_%02d_c2_%d.txt",
                                             out_dir, saved_count, n, c1, h3p, st.cov2.sz);
                                    save_crystal(fn, vv, st, (n >= 368) ? "JACKPOT_368" : "HIGH_PORT_367");
                                    if (n >= 368 || new_best || saved_count <= 25 || saved_count % 10 == 0) {
                                        printf("[%.1fs | T%02d R%d #%03d] n=%d cov1=%2d cov2=%3d H=(%d,%d,%d,%d,%d)%s\n",
                                               omp_get_wtime() - t0, tid, role, saved_count, n, c1, st.cov2.sz,
                                               st.hcnt[1], st.hcnt[2], st.hcnt[3], st.hcnt[4], st.hcnt[5],
                                               (n >= 368) ? " *** JACKPOT 368!! ***" : (new_best ? " *NEW RECORD*" : ""));
                                        fflush(stdout);
                                    }
                                }
                            }
                        }
                    }
                }

                double new_E = eval_E(frac);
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
    printf("\n=== [port_crystal_hunter DONE in %.1fs | %.2fM steps (%.2fM/s) | saved=%d | best_n=%d best_cov1=%d best_h3+=%d best_cov2=%d] ===\n",
           el, total_steps.load() / 1e6, total_steps.load() / (1e6 * el),
           saved_count, best_n, best_cov1_367, best_h3_367, best_cov2_367);
    fflush(stdout);
    return 0;
}
