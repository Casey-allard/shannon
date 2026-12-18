// Cycle 6 — STRIKE C2-6 (`#68`, `#70`, `#72`):
//   ULTRA-FAST BIT-SLICED `AND + POPCOUNT` TABU / (2,1) / (3,2)-SWAP ENGINE ON
//   G_343 \boxtimes G_343  (117,649 cosets of [10,4]_7 = H_5 (+) H_5, |H| = 2,401)!
//
// Why this is a genuinely untried surgical Strike C2 shot:
//   - Earlier exact LP (strike_c2_ef_subcode_quotient.py) proved that for non-degenerate
//     2D subcodes H_5 <= EF(5,2) (deg = 174, 186, 200 in G_343 = C_7^5 / H_5):
//       theta(G_343)  = 8.202911  =>  theta(G_343^2)  = 67.288  (161,558 verts — ZERO Lovasz loss!)
//       theta'(G_343) = 8.174306  =>  theta'(G_343^2) = 66.819  (160,433 verts!)
//       alpha(G_343)  = 7 (EXACT), giving an explicit 49-coset seed (117,649 verts) in G_343^2!
//   - Reaching 57 cosets in G_343 \boxtimes G_343 gives 57 * 2,401 = 136,857 in C_7^{10}
//     => Theta(C_7) >= 3.263075 > 3.258840066218353 (INSTANT WORLD RECORD)!
//
// Bit-Sliced `AND + POPCOUNT` Compute Multiplier (Rule #7):
//   - |U| <= 64 fits inside ONE uint64_t!
//   - Precompute row_hit[a] (343 uint64_t's) and col_hit[b] (343 uint64_t's) in L1 cache!
//   - For EVERY (a, b) in 343 x 343 = 117,649 vertices:
//       mask = row_hit[a] & col_hit[b]   (1 cycle!)
//       deg  = __builtin_popcountll(mask) (1 cycle!)
//   - Scans ALL 117,649 vertices for ALL 0-conf, ALL 1-conf ((2,1)-swaps!), AND ALL 2-conf
//     ((3,2)-swaps!) in ~50 microseconds per full-graph scan!
//
// Build:
//   CUDA_VISIBLE_DEVICES="" g++ -O3 -march=native -fopenmp -std=c++17 strike_c2_g343sq_tabu.cpp -o ../scratch/g343sq_bin

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

static constexpr int N3 = 343;
static constexpr int POW7_3[3] = {49, 7, 1};

struct G343 {
    int deg = 0;
    int H5[2][5];
    int P5[3][5];
    uint8_t ind[N3];        // 1 iff adjacent in G_343 (excluding 0)
    uint8_t adj[N3][N3];    // closed neighborhood: adj[u][v] = 1 iff u==v or (u-v) in S
    uint64_t adj_bits[N3][6]; // 343-bit closed-nb bitmask per vertex
    std::vector<int> ef_seed7; // exact 7-vertex IS = EF(5,2) / H_5!
};

static int inv7(int a) {
    a %= 7; if (a < 0) a += 7;
    static constexpr int INV[7] = {0, 1, 4, 5, 2, 3, 6};
    return INV[a];
}

static bool build_g343_from_subcode(const int M23[2][3], G343 &g) {
    // Exact certified EF(5,2) generator from strike_c2_ef_subcode_quotient.py
    static constexpr int G_EF[3][5] = {
        {6, 2, 1, 0, 0},
        {4, 3, 0, 1, 0},
        {1, 3, 0, 0, 1}
    };
    int H[2][5];
    for (int r = 0; r < 2; ++r)
        for (int c = 0; c < 5; ++c) {
            int s = 0;
            for (int k = 0; k < 3; ++k) s += M23[r][k] * G_EF[k][c];
            H[r][c] = s % 7;
        }
    // RREF H (2 x 5)
    int R[2][5];
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 5; ++c) R[r][c] = H[r][c];
    int pivs[2] = {-1, -1}, rcur = 0;
    for (int c = 0; c < 5 && rcur < 2; ++c) {
        int piv = -1;
        for (int r = rcur; r < 2; ++r) if (R[r][c] != 0) { piv = r; break; }
        if (piv == -1) continue;
        if (piv != rcur) for (int j = 0; j < 5; ++j) std::swap(R[rcur][j], R[piv][j]);
        int iv = inv7(R[rcur][c]);
        for (int j = 0; j < 5; ++j) R[rcur][j] = (R[rcur][j] * iv) % 7;
        for (int r = 0; r < 2; ++r) {
            if (r != rcur && R[r][c] != 0) {
                int f = R[r][c];
                for (int j = 0; j < 5; ++j) R[r][j] = (R[r][j] - f * R[rcur][j] + 49) % 7;
            }
        }
        pivs[rcur++] = c;
    }
    if (rcur != 2) return false;
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 5; ++c) g.H5[r][c] = R[r][c];

    // Parity check P5 (3 x 5)
    int free_c[3], fc = 0;
    for (int c = 0; c < 5; ++c) if (c != pivs[0] && c != pivs[1]) free_c[fc++] = c;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 5; ++j) g.P5[i][j] = 0;
        g.P5[i][free_c[i]] = 1;
        g.P5[i][pivs[0]] = (7 - R[0][free_c[i]]) % 7;
        g.P5[i][pivs[1]] = (7 - R[1][free_c[i]]) % 7;
    }

    // Build S_H = P5({-1,0,1}^5) \ {0}
    for (int i = 0; i < N3; ++i) g.ind[i] = 0;
    for (int m = 0; m < 243; ++m) {
        int x[5], tm = m;
        for (int j = 0; j < 5; ++j) { x[j] = ((tm % 3) - 1 + 7) % 7; tm /= 3; }
        int syn[3] = {0, 0, 0};
        for (int i = 0; i < 3; ++i) {
            int s = 0;
            for (int j = 0; j < 5; ++j) s += g.P5[i][j] * x[j];
            syn[i] = s % 7;
        }
        int id = syn[0] * 49 + syn[1] * 7 + syn[2];
        g.ind[id] = 1;
    }
    g.ind[0] = 0;
    g.deg = 0;
    for (int i = 0; i < N3; ++i) g.deg += g.ind[i];

    // Build closed-neighborhood adjacency matrix & bitmasks
    int c3[N3][3];
    for (int u = 0; u < N3; ++u) { c3[u][0] = u / 49; c3[u][1] = (u / 7) % 7; c3[u][2] = u % 7; }
    for (int u = 0; u < N3; ++u) {
        for (int w = 0; w < 6; ++w) g.adj_bits[u][w] = 0ULL;
        for (int v = 0; v < N3; ++v) {
            int d0 = (c3[u][0] - c3[v][0] + 7) % 7;
            int d1 = (c3[u][1] - c3[v][1] + 7) % 7;
            int d2 = (c3[u][2] - c3[v][2] + 7) % 7;
            int did = d0 * 49 + d1 * 7 + d2;
            uint8_t cl = (u == v || g.ind[did]) ? 1 : 0;
            g.adj[u][v] = cl;
            if (cl) g.adj_bits[u][v >> 6] |= (1ULL << (v & 63));
        }
    }

    // Build exact 7-vertex EF(5,2)/H_5 seed!
    g.ef_seed7.clear();
    uint8_t seen[N3] = {0};
    for (int a0 = 0; a0 < 7; ++a0)
        for (int a1 = 0; a1 < 7; ++a1)
            for (int a2 = 0; a2 < 7; ++a2) {
                int cw[5];
                for (int j = 0; j < 5; ++j)
                    cw[j] = (a0 * G_EF[0][j] + a1 * G_EF[1][j] + a2 * G_EF[2][j]) % 7;
                int syn[3];
                for (int i = 0; i < 3; ++i) {
                    int s = 0; for (int j = 0; j < 5; ++j) s += g.P5[i][j] * cw[j]; syn[i] = s % 7;
                }
                int id = syn[0] * 49 + syn[1] * 7 + syn[2];
                if (!seen[id]) { seen[id] = 1; g.ef_seed7.push_back(id); }
            }
    return (g.ef_seed7.size() == 7);
}

struct Pair { uint16_t a, b; };

static bool verify_is_g343sq(const G343 &g, const std::vector<Pair> &U) {
    for (size_t i = 0; i < U.size(); ++i)
        for (size_t j = i + 1; j < U.size(); ++j)
            if (g.adj[U[i].a][U[j].a] && g.adj[U[i].b][U[j].b]) return false;
    return true;
}

static void run_g343sq_forge(const G343 &g, const std::string &tag, double budget_sec, int n_threads,
                             int &out_best_sz, std::vector<Pair> &out_best_U, uint64_t &out_scans,
                             int &out_49_c0, int &out_49_c1, int &out_49_c2) {
    // First: exact 0/1/2-conflict audit of the 49-coset seed EF(5,2)^2 / H!
    std::vector<Pair> seed49;
    for (int a : g.ef_seed7) for (int b : g.ef_seed7) seed49.push_back({(uint16_t)a, (uint16_t)b});
    uint64_t rh0[N3] = {0}, ch0[N3] = {0};
    for (int i = 0; i < 49; ++i) {
        uint64_t bit = 1ULL << i;
        for (int a = 0; a < N3; ++a) if (g.adj[a][seed49[i].a]) rh0[a] |= bit;
        for (int b = 0; b < N3; ++b) if (g.adj[b][seed49[i].b]) ch0[b] |= bit;
    }
    int c0 = 0, c1 = 0, c2 = 0;
    for (int a = 0; a < N3; ++a) {
        uint64_t ra = rh0[a];
        for (int b = 0; b < N3; ++b) {
            int pc = __builtin_popcountll(ra & ch0[b]);
            if (pc == 0) c0++;
            else if (pc == 1) c1++;
            else if (pc == 2) c2++;
        }
    }
    out_49_c0 = c0; out_49_c1 = c1; out_49_c2 = c2;
    std::cout << "  [" << tag << " (deg=" << g.deg << ")] Seed49 exact scan (117,649v): "
              << "0-conf=" << c0 << ", 1-conf=" << c1 << " (ext=" << (c1 - 49) << "), 2-conf=" << c2 << std::endl;

    auto t0 = std::chrono::steady_clock::now();
    std::mutex mtx;
    out_best_sz = 49;
    out_best_U = seed49;
    std::atomic<uint64_t> scans{0};

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20261010ULL + 997ULL * (uint64_t)tid + 131ULL * (uint64_t)g.deg);

        // Half threads start from kicked Seed49 (delete k in 3..12 vertices from 49 and climb!),
        // half start completely cold from scratch!
        std::vector<Pair> U;
        uint64_t row_hit[N3], col_hit[N3];

        auto rebuild_masks = [&]() {
            for (int i = 0; i < N3; ++i) { row_hit[i] = 0ULL; col_hit[i] = 0ULL; }
            for (size_t idx = 0; idx < U.size(); ++idx) {
                uint64_t bit = 1ULL << idx;
                uint16_t ua = U[idx].a, ub = U[idx].b;
                for (int a = 0; a < N3; ++a) if (g.adj[a][ua]) row_hit[a] |= bit;
                for (int b = 0; b < N3; ++b) if (g.adj[b][ub]) col_hit[b] |= bit;
            }
        };

        std::vector<Pair> free_v;
        std::vector<Pair> one_by_i[64];
        std::vector<std::pair<uint16_t, Pair>> two_list; // (packed i*64+j, vertex)
        free_v.reserve(4096);
        for (int i = 0; i < 64; ++i) one_by_i[i].reserve(256);
        two_list.reserve(8192);

        auto init_run = [&](int restart) {
            U.clear();
            if ((tid + restart) % 2 == 0) {
                U = seed49;
                // Kick out k = 3..14 random vertices from Seed49 to break out of the 49-basin!
                int kick = 3 + (int)(rng() % 12);
                for (int k = 0; k < kick && !U.empty(); ++k) {
                    size_t p = rng() % U.size();
                    U[p] = U.back(); U.pop_back();
                }
            } else {
                // Pure cold random vertex start
                U.push_back({(uint16_t)(rng() % N3), (uint16_t)(rng() % N3)});
            }
            rebuild_masks();
        };

        int restart = 0;
        init_run(0);
        int stag = 0;
        uint64_t loc_scans = 0;

        while (true) {
            if ((loc_scans & 63) == 0) {
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= budget_sec) break;
            }
            // Full 117,649-vertex bit-sliced AND+POPCOUNT scan (~50 us)!
            free_v.clear();
            int nU = (int)U.size();
            for (int i = 0; i < nU; ++i) one_by_i[i].clear();
            two_list.clear();
            bool want_two = (stag > 8 && nU >= 40 && nU <= 62);

            for (int a = 0; a < N3; ++a) {
                uint64_t ra = row_hit[a];
                for (int b = 0; b < N3; ++b) {
                    uint64_t m = ra & col_hit[b];
                    if (m == 0ULL) {
                        free_v.push_back({(uint16_t)a, (uint16_t)b});
                    } else if ((m & (m - 1ULL)) == 0ULL) {
                        int idx = __builtin_ctzll(m);
                        if (U[idx].a != a || U[idx].b != b) one_by_i[idx].push_back({(uint16_t)a, (uint16_t)b});
                    } else if (want_two) {
                        uint64_t m2 = m & (m - 1ULL);
                        if ((m2 & (m2 - 1ULL)) == 0ULL && two_list.size() < 8000) {
                            int i1 = __builtin_ctzll(m);
                            int i2 = __builtin_ctzll(m2);
                            two_list.push_back({(uint16_t)(i1 * 64 + i2), {(uint16_t)a, (uint16_t)b}});
                        }
                    }
                }
            }
            loc_scans++;

            // 1. Free +1 additions (greedy fill!)
            if (!free_v.empty()) {
                Pair p = free_v[rng() % free_v.size()];
                if (U.size() < 63) {
                    U.push_back(p);
                    rebuild_masks();
                    stag = 0;
                    if ((int)U.size() > out_best_sz) {
                        std::lock_guard<std::mutex> lk(mtx);
                        if ((int)U.size() > out_best_sz) {
                            out_best_sz = (int)U.size();
                            out_best_U = U;
                            std::cout << "  *** NEW BEST [" << tag << " | t" << tid << "]: |U| = " << out_best_sz
                                      << " (" << out_best_sz * 2401 << " verts, rate="
                                      << std::setprecision(8) << std::pow((double)(out_best_sz * 2401), 0.1)
                                      << ") ***" << std::endl;
                        }
                    }
                    continue;
                }
            }

            // 2. Exact (2,1)-swap check across ALL i in 0..nU-1!
            bool did_21 = false;
            int start_i = (int)(rng() % nU);
            for (int off = 0; off < nU && !did_21; ++off) {
                int i = (start_i + off) % nU;
                const auto &cands = one_by_i[i];
                int nc = (int)cands.size();
                if (nc < 2) continue;
                for (int p = 0; p < nc && !did_21; ++p) {
                    for (int q = p + 1; q < nc; ++q) {
                        if (!(g.adj[cands[p].a][cands[q].a] && g.adj[cands[p].b][cands[q].b])) {
                            U[i] = cands[p];
                            if (U.size() < 63) U.push_back(cands[q]);
                            rebuild_masks();
                            did_21 = true;
                            stag = 0;
                            if ((int)U.size() > out_best_sz) {
                                std::lock_guard<std::mutex> lk(mtx);
                                if ((int)U.size() > out_best_sz) {
                                    out_best_sz = (int)U.size();
                                    out_best_U = U;
                                    std::cout << "  *** NEW BEST (2,1) [" << tag << " | t" << tid << "]: |U| = "
                                              << out_best_sz << " (" << out_best_sz * 2401 << " verts) ***" << std::endl;
                                }
                            }
                            break;
                        }
                    }
                }
            }
            if (did_21) continue;

            // 3. Exact (3,2)-swap check if triggered!
            bool did_32 = false;
            if (want_two && !two_list.empty()) {
                std::sort(two_list.begin(), two_list.end(),
                          [](const auto &x, const auto &y) { return x.first < y.first; });
                for (size_t s = 0; s < two_list.size() && !did_32; ) {
                    size_t e = s + 1;
                    while (e < two_list.size() && two_list[e].first == two_list[s].first) e++;
                    int cnt = (int)(e - s);
                    if (cnt >= 3) {
                        int i1 = two_list[s].first / 64, i2 = two_list[s].first % 64;
                        // Combine two_list[s..e) + one_by_i[i1] + one_by_i[i2] (up to 64 cands) and check for triangle of non-edges!
                        std::vector<Pair> pool;
                        for (size_t k = s; k < std::min(e, s + 40); ++k) pool.push_back(two_list[k].second);
                        for (size_t k = 0; k < std::min(one_by_i[i1].size(), (size_t)12); ++k) pool.push_back(one_by_i[i1][k]);
                        for (size_t k = 0; k < std::min(one_by_i[i2].size(), (size_t)12); ++k) pool.push_back(one_by_i[i2][k]);
                        int np = (int)pool.size();
                        for (int x = 0; x < np && !did_32; ++x)
                            for (int y = x + 1; y < np && !did_32; ++y) {
                                if (g.adj[pool[x].a][pool[y].a] && g.adj[pool[x].b][pool[y].b]) continue;
                                for (int z = y + 1; z < np; ++z) {
                                    if (!(g.adj[pool[x].a][pool[z].a] && g.adj[pool[x].b][pool[z].b]) &&
                                        !(g.adj[pool[y].a][pool[z].a] && g.adj[pool[y].b][pool[z].b])) {
                                        U[i1] = pool[x]; U[i2] = pool[y];
                                        if (U.size() < 63) U.push_back(pool[z]);
                                        rebuild_masks();
                                        did_32 = true;
                                        stag = 0;
                                        if ((int)U.size() > out_best_sz) {
                                            std::lock_guard<std::mutex> lk(mtx);
                                            if ((int)U.size() > out_best_sz) {
                                                out_best_sz = (int)U.size();
                                                out_best_U = U;
                                                std::cout << "  *** NEW BEST (3,2) [" << tag << " | t" << tid << "]: |U| = "
                                                          << out_best_sz << " (" << out_best_sz * 2401 << " verts) ***" << std::endl;
                                            }
                                        }
                                        break;
                                    }
                                }
                            }
                    }
                    s = e;
                }
            }
            if (did_32) continue;

            // 4. Plateau (1,1) rattle or kick/restart
            std::vector<int> mobile;
            for (int i = 0; i < nU; ++i) if (!one_by_i[i].empty()) mobile.push_back(i);
            if (!mobile.empty() && stag < 40) {
                int i = mobile[rng() % mobile.size()];
                U[i] = one_by_i[i][rng() % one_by_i[i].size()];
                rebuild_masks();
                stag++;
            } else if (stag < 80 && nU > 10) {
                // Random k-kick (remove 3..7 vertices and rebuild!)
                int kick = 3 + (int)(rng() % 5);
                for (int k = 0; k < kick && !U.empty(); ++k) {
                    size_t p = rng() % U.size();
                    U[p] = U.back(); U.pop_back();
                }
                rebuild_masks();
                stag += 15;
            } else {
                restart++;
                init_run(restart);
                stag = 0;
            }
        }
        scans.fetch_add(loc_scans, std::memory_order_relaxed);
    }
    out_scans = scans.load();
    bool ok = verify_is_g343sq(g, out_best_U);
    std::cout << "  [" << tag << "] Done: scans=" << out_scans << " | best |U|=" << out_best_sz
              << " (" << out_best_sz * 2401 << "v, rate=" << std::setprecision(8)
              << std::pow((double)(out_best_sz * 2401), 0.1) << ", verified=" << (ok ? "PASS" : "FAIL")
              << ")" << std::endl;
}

int main() {
    std::cout << "================================================================================\n"
              << "CYCLE 6 STRIKE C2-6: BIT-SLICED AND+POPCOUNT FORGE ON G_343 \\boxtimes G_343\n"
              << "(Non-degenerate EF(5,2) subcodes: theta'=8.1646..8.1743, target >= 57 = 136,857v)\n"
              << "================================================================================\n"
              << std::flush;

    // Enumerate the 57 2D subcodes of EF(5,2) and pick 1 each of deg=174, 186, 200!
    std::vector<G343> picks;
    int want_degs[3] = {174, 186, 200};
    for (int wd : want_degs) {
        bool found = false;
        for (int a0 = 0; a0 < 7 && !found; ++a0)
        for (int a1 = 0; a1 < 7 && !found; ++a1)
        for (int a2 = 0; a2 < 7 && !found; ++a2) {
            if (!a0 && !a1 && !a2) continue;
            for (int b0 = 0; b0 < 7 && !found; ++b0)
            for (int b1 = 0; b1 < 7 && !found; ++b1)
            for (int b2 = 0; b2 < 7 && !found; ++b2) {
                if (!b0 && !b1 && !b2) continue;
                int M[2][3] = {{a0, a1, a2}, {b0, b1, b2}};
                G343 g;
                if (build_g343_from_subcode(M, g) && g.deg == wd) {
                    picks.push_back(g);
                    found = true;
                }
            }
        }
    }

    std::ofstream ofs("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c2_g343sq_tabu_out.json");
    ofs << std::setprecision(10) << "{\n  \"results\": [\n";
    for (size_t i = 0; i < picks.size(); ++i) {
        int bsz = 0, c0 = 0, c1 = 0, c2 = 0;
        std::vector<Pair> bU;
        uint64_t scans = 0;
        std::string tag = "G343sq_deg" + std::to_string(picks[i].deg);
        run_g343sq_forge(picks[i], tag, 12.0, 12, bsz, bU, scans, c0, c1, c2);
        ofs << "    {\"tag\": \"" << tag << "\", \"deg_G343\": " << picks[i].deg
            << ", \"seed49_0conf\": " << c0 << ", \"seed49_1conf\": " << c1
            << ", \"seed49_2conf\": " << c2 << ", \"scans\": " << scans
            << ", \"best_cosets\": " << bsz << ", \"best_verts\": " << bsz * 2401
            << ", \"rate10\": " << std::pow((double)(bsz * 2401), 0.1)
            << ", \"verified\": " << (verify_is_g343sq(picks[i], bU) ? "true" : "false")
            << "}" << (i + 1 < picks.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    ofs.close();
    std::cout << "Saved to strike_c2_g343sq_tabu_out.json" << std::endl;
    return 0;
}
