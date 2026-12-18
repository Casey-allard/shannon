// Fast 10-thread bit-parallel C_7^4 extremal search (N >= 109 hunt) & 108-orbit forensic atlas.
// Zero heuristic assumptions on final witnesses: any >= 109 candidate undergoes exact independent verification.

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <numeric>
#include <omp.h>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using u64 = uint64_t;
static inline int popc(u64 x) { return __builtin_popcountll(x); }
static inline int ctz(u64 x) { return __builtin_ctzll(x); }

static constexpr int NV = 2401;
static std::array<int, 81> QUAD_CLOSED_NBR[NV];
static std::array<int, 80> QUAD_OPEN_NBR[NV];
static u64 QUAD_NBR_MASK[NV][38];
static std::array<int, 27> CUBE_CLOSED_NBR[343];
static int AUT4_LIN_LUT[384][NV]; // 24 perms * 16 signs

static void init_geom() {
    for (int v = 0; v < 343; ++v) {
        int a = v / 49, b = (v % 49) / 7, c = v % 7;
        int idx = 0;
        for (int da : {-1, 0, 1})
            for (int db : {-1, 0, 1})
                for (int dc : {-1, 0, 1})
                    CUBE_CLOSED_NBR[v][idx++] = ((a + da + 7) % 7) * 49 + ((b + db + 7) % 7) * 7 + ((c + dc + 7) % 7);
    }
    for (int v = 0; v < NV; ++v) {
        std::memset(QUAD_NBR_MASK[v], 0, sizeof(QUAD_NBR_MASK[v]));
        int w0 = v / 343, r = v % 343, w1 = r / 49, w2 = (r % 49) / 7, w3 = r % 7;
        int ic = 0, io = 0;
        for (int d0 : {-1, 0, 1})
            for (int d1 : {-1, 0, 1})
                for (int d2 : {-1, 0, 1})
                    for (int d3 : {-1, 0, 1}) {
                        int u = ((((w0 + d0 + 7) % 7) * 7 + (w1 + d1 + 7) % 7) * 7 + (w2 + d2 + 7) % 7) * 7 + (w3 + d3 + 7) % 7;
                        QUAD_CLOSED_NBR[v][ic++] = u;
                        QUAD_NBR_MASK[v][u >> 6] |= (1ULL << (u & 63));
                        if (u != v) QUAD_OPEN_NBR[v][io++] = u;
                    }
        assert(ic == 81 && io == 80);
    }
    int perms[24][4];
    int p[4] = {0, 1, 2, 3};
    int pi = 0;
    do {
        for (int k = 0; k < 4; ++k) perms[pi][k] = p[k];
        pi++;
    } while (std::next_permutation(p, p + 4));
    assert(pi == 24);

    for (int gi = 0; gi < 384; ++gi) {
        int pr = gi >> 4, sm = gi & 15;
        int s0 = (sm & 1) ? 6 : 1, s1 = (sm & 2) ? 6 : 1, s2 = (sm & 4) ? 6 : 1, s3 = (sm & 8) ? 6 : 1;
        for (int v = 0; v < NV; ++v) {
            int c[4] = {v / 343, (v % 343) / 49, (v % 49) / 7, v % 7};
            int n0 = (s0 * c[perms[pr][0]]) % 7;
            int n1 = (s1 * c[perms[pr][1]]) % 7;
            int n2 = (s2 * c[perms[pr][2]]) % 7;
            int n3 = (s3 * c[perms[pr][3]]) % 7;
            AUT4_LIN_LUT[gi][v] = ((n0 * 7 + n1) * 7 + n2) * 7 + n3;
        }
    }
}

static bool verify_exact_indep(const std::vector<int>& S) {
    int n = (int)S.size();
    std::vector<bool> seen(NV, false);
    for (int v : S) {
        if (v < 0 || v >= NV || seen[v]) return false;
        seen[v] = true;
    }
    for (int i = 0; i < n; ++i) {
        int a0 = S[i] / 343, a1 = (S[i] % 343) / 49, a2 = (S[i] % 49) / 7, a3 = S[i] % 7;
        for (int j = i + 1; j < n; ++j) {
            int b0 = S[j] / 343, b1 = (S[j] % 343) / 49, b2 = (S[j] % 49) / 7, b3 = S[j] % 7;
            auto adj = [](int x, int y) { int d = std::abs(x - y); return d <= 1 || d == 6; };
            if (adj(a0, b0) && adj(a1, b1) && adj(a2, b2) && adj(a3, b3)) return false;
        }
    }
    return true;
}

struct QuadCanon {
    std::vector<uint16_t> pts;
    int stab;
    bool operator<(const QuadCanon& o) const { return pts < o.pts; }
};

static QuadCanon canonicalize_quad(const std::vector<int>& S) {
    int n = (int)S.size();
    std::vector<int> pts(S.begin(), S.end());
    std::vector<uint16_t> best(n, 9999), cur(n);
    int stab = 0;

    // Precompute shifted coord diffs for each anchor
    int c_all[128][4];
    for (int i = 0; i < n; ++i) {
        c_all[i][0] = pts[i] / 343;
        c_all[i][1] = (pts[i] % 343) / 49;
        c_all[i][2] = (pts[i] % 49) / 7;
        c_all[i][3] = pts[i] % 7;
    }

    for (int a = 0; a < n; ++a) {
        int ax0 = c_all[a][0], ax1 = c_all[a][1], ax2 = c_all[a][2], ax3 = c_all[a][3];
        int diffs[128];
        for (int i = 0; i < n; ++i) {
            int d0 = (c_all[i][0] - ax0 + 7) % 7;
            int d1 = (c_all[i][1] - ax1 + 7) % 7;
            int d2 = (c_all[i][2] - ax2 + 7) % 7;
            int d3 = (c_all[i][3] - ax3 + 7) % 7;
            diffs[i] = ((d0 * 7 + d1) * 7 + d2) * 7 + d3;
        }
        for (int gi = 0; gi < 384; ++gi) {
            const int* lut = AUT4_LIN_LUT[gi];
            // Anchor image is 0, check min non-zero element for fast early rejection!
            int second_min = 9999;
            for (int i = 0; i < n; ++i) {
                int v = lut[diffs[i]];
                cur[i] = (uint16_t)v;
                if (v > 0 && v < second_min) second_min = v;
            }
            if ((uint16_t)second_min > best[1]) continue;
            std::sort(cur.begin(), cur.end());
            if (cur < best) {
                best = cur;
                stab = 1;
            } else if (cur == best) {
                stab++;
            }
        }
    }
    return {best, stab};
}

struct State {
    std::vector<int> S;
    bool in_s[NV]{};
    int deg[NV]{};
    int blk_xor[NV]{}; // exact unique blocker when deg[u] == 1!

    void init_from(const std::vector<int>& pts) {
        S.clear();
        std::memset(in_s, 0, sizeof(in_s));
        std::memset(deg, 0, sizeof(deg));
        std::memset(blk_xor, 0, sizeof(blk_xor));
        for (int v : pts) add_v(v);
    }

    inline void add_v(int v) {
        assert(!in_s[v] && deg[v] == 0);
        in_s[v] = true;
        S.push_back(v);
        for (int u : QUAD_OPEN_NBR[v]) {
            deg[u]++;
            blk_xor[u] ^= v;
        }
    }

    inline void rem_v(int v) {
        assert(in_s[v]);
        in_s[v] = false;
        for (size_t i = 0; i < S.size(); ++i) {
            if (S[i] == v) { S[i] = S.back(); S.pop_back(); break; }
        }
        for (int u : QUAD_OPEN_NBR[v]) {
            deg[u]--;
            blk_xor[u] ^= v;
        }
    }

    inline void greedy_fill(std::mt19937_64& rng) {
        int free_v[NV];
        int nf = 0;
        for (int v = 0; v < NV; ++v) {
            if (!in_s[v] && deg[v] == 0) free_v[nf++] = v;
        }
        if (nf == 0) return;
        if (nf == 1) { add_v(free_v[0]); return; }
        std::shuffle(free_v, free_v + nf, rng);
        for (int i = 0; i < nf; ++i) {
            int v = free_v[i];
            if (!in_s[v] && deg[v] == 0) add_v(v);
        }
    }
};

struct OrbitRecord {
    std::vector<uint16_t> pts;
    int stab;
    std::array<std::array<int, 7>, 4> canon_profs;
    int max_band, min_band, cnt32, cnt33, max_slab, cnt10_slabs, max_tube;
    int max_band10s;
    int extendable_32bands;
    int deg1_total;
    bool all_axes_same_prof;
};

static std::array<int, 7> canon_d7(std::array<int, 7> p) {
    std::array<int, 7> best = p;
    for (int sh = 0; sh < 7; ++sh) {
        std::array<int, 7> f, b;
        for (int i = 0; i < 7; ++i) {
            f[i] = p[(sh + i) % 7];
            b[i] = p[(sh - i + 7) % 7];
        }
        if (f < best) best = f;
        if (b < best) best = b;
    }
    return best;
}

static OrbitRecord analyze_record(const std::vector<uint16_t>& pts, int stab) {
    OrbitRecord rec{};
    rec.pts = pts;
    rec.stab = stab;
    rec.max_band = 0;
    rec.min_band = 999;
    rec.cnt32 = 0;
    rec.cnt33 = 0;
    rec.max_slab = 0;
    rec.cnt10_slabs = 0;
    rec.max_tube = 0;
    rec.max_band10s = 0;
    rec.extendable_32bands = 0;

    bool in_s[NV] = {};
    int deg[NV] = {};
    for (uint16_t v : pts) {
        in_s[v] = true;
        for (int u : QUAD_OPEN_NBR[v]) deg[u]++;
    }
    for (int u = 0; u < NV; ++u) if (!in_s[u] && deg[u] == 1) rec.deg1_total++;

    for (int ax = 0; ax < 4; ++ax) {
        std::array<int, 7> sc{};
        std::vector<int> slices[7];
        for (uint16_t v : pts) {
            int c[4] = {v / 343, (v % 343) / 49, (v % 49) / 7, v % 7};
            sc[c[ax]]++;
            int c3 = 0;
            for (int k = 0; k < 4; ++k) if (k != ax) c3 = c3 * 7 + c[k];
            slices[c[ax]].push_back(c3);
        }
        rec.canon_profs[ax] = canon_d7(sc);
        for (int t = 0; t < 7; ++t) {
            int b = sc[t] + sc[(t + 1) % 7];
            rec.max_band = std::max(rec.max_band, b);
            rec.min_band = std::min(rec.min_band, b);
            if (b == 32) rec.cnt32++;
            if (b == 33) rec.cnt33++;

            // 3D band analysis
            std::vector<int> B = slices[t];
            B.insert(B.end(), slices[(t + 1) % 7].begin(), slices[(t + 1) % 7].end());
            int sum10 = 0;
            for (int sub = 0; sub < 3; ++sub) {
                int s3[7] = {};
                for (int u : B) {
                    int cc = (sub == 0) ? (u / 49) : ((sub == 1) ? ((u % 49) / 7) : (u % 7));
                    s3[cc]++;
                }
                for (int i = 0; i < 7; ++i) if (s3[i] + s3[(i + 1) % 7] == 10) sum10++;
            }
            rec.max_band10s = std::max(rec.max_band10s, sum10);
            if (b == 32) {
                bool cdom[343] = {};
                for (int u : B) for (int w : CUBE_CLOSED_NBR[u]) cdom[w] = true;
                bool ext = false;
                for (int w = 0; w < 343; ++w) if (!cdom[w]) { ext = true; break; }
                if (ext) rec.extendable_32bands++;
            }
        }
    }
    std::sort(rec.canon_profs.begin(), rec.canon_profs.end());
    rec.all_axes_same_prof = (rec.canon_profs[0] == rec.canon_profs[3]);

    for (int a1 = 0; a1 < 4; ++a1) {
        for (int a2 = a1 + 1; a2 < 4; ++a2) {
            int g[7][7] = {};
            for (uint16_t v : pts) {
                int c[4] = {v / 343, (v % 343) / 49, (v % 49) / 7, v % 7};
                g[c[a1]][c[a2]]++;
            }
            for (int i = 0; i < 7; ++i)
                for (int j = 0; j < 7; ++j) {
                    int s = g[i][j] + g[(i+1)%7][j] + g[i][(j+1)%7] + g[(i+1)%7][(j+1)%7];
                    rec.max_slab = std::max(rec.max_slab, s);
                    if (s == 10) rec.cnt10_slabs++;
                }
        }
    }
    for (int fa = 0; fa < 4; ++fa) {
        int fixed[3], nf = 0;
        for (int k = 0; k < 4; ++k) if (k != fa) fixed[nf++] = k;
        int g[7][7][7] = {};
        for (uint16_t v : pts) {
            int c[4] = {v / 343, (v % 343) / 49, (v % 49) / 7, v % 7};
            g[c[fixed[0]]][c[fixed[1]]][c[fixed[2]]]++;
        }
        for (int i = 0; i < 7; ++i)
            for (int j = 0; j < 7; ++j)
                for (int k = 0; k < 7; ++k) {
                    int tot = 0;
                    for (int di : {0, 1}) for (int dj : {0, 1}) for (int dk : {0, 1})
                        tot += g[(i+di)%7][(j+dj)%7][(k+dk)%7];
                    rec.max_tube = std::max(rec.max_tube, tot);
                }
    }
    return rec;
}

int main(int argc, char** argv) {
    int threads = 10;
    int num_workers = 80;
    int steps_per_worker = 8000;
    std::string seed_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL4_d4_sz108.txt";
    std::string out_json = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/atlas_108_summary.json";
    std::string out_orbits = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/atlas_108_orbits.txt";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--threads" && i + 1 < argc) threads = std::min(10, std::stoi(argv[++i]));
        else if (a == "--workers" && i + 1 < argc) num_workers = std::stoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps_per_worker = std::stoi(argv[++i]);
    }
    omp_set_num_threads(threads);
    init_geom();

    std::vector<int> seed_pts;
    {
        std::ifstream ifs(seed_path);
        int v;
        while (ifs >> v) seed_pts.push_back(v);
        assert(seed_pts.size() == 108 && verify_exact_indep(seed_pts));
    }

    auto t0 = std::chrono::steady_clock::now();
    std::map<std::vector<uint16_t>, int> orbit_map;
    std::mutex mtx;
    std::atomic<int> best_found{108};
    std::vector<int> best_witness;
    std::atomic<uint64_t> hits108{0}, swaps12{0};

    #pragma omp parallel
    {
        State st;
        std::vector<int> blk_list[NV];

        #pragma omp for schedule(dynamic, 1)
        for (int w = 0; w < num_workers; ++w) {
            std::mt19937_64 rng(0xD4F07E5700000001ULL ^ ((uint64_t)w * 0x9E3779B97F4A7C15ULL));
            if (w % 4 == 0) {
                // Start fresh from empty via randomized greedy
                st.init_from({});
                st.greedy_fill(rng);
            } else {
                // Start from seed + melt 15..35 vertices
                st.init_from(seed_pts);
                int drop = 15 + (int)(rng() % 21);
                for (int k = 0; k < drop && !st.S.empty(); ++k) {
                    int idx = (int)(rng() % st.S.size());
                    st.rem_v(st.S[idx]);
                }
                st.greedy_fill(rng);
            }

            std::vector<std::vector<uint16_t>> worker_108s;
            for (int step = 0; step < steps_per_worker; ++step) {
                if ((int)st.S.size() >= 109) {
                    assert(verify_exact_indep(st.S));
                    std::lock_guard<std::mutex> lk(mtx);
                    if ((int)st.S.size() > best_found.load()) {
                        best_found.store((int)st.S.size());
                        best_witness = st.S;
                    }
                    std::cout << "!!! FOUND SIZE " << st.S.size() << " !!!\n" << std::flush;
                }
                if ((int)st.S.size() == 108) {
                    hits108.fetch_add(1, std::memory_order_relaxed);
                    std::vector<uint16_t> raw(st.S.begin(), st.S.end());
                    std::sort(raw.begin(), raw.end());
                    worker_108s.push_back(std::move(raw));
                }

                // Collect 1-blocked lists
                for (int b : st.S) blk_list[b].clear();
                for (int u = 0; u < NV; ++u) {
                    if (!st.in_s[u] && st.deg[u] == 1) {
                        blk_list[st.blk_xor[u]].push_back(u);
                    }
                }

                // Try (1,2) swap
                bool imp = false;
                for (int b : st.S) {
                    const auto& cands = blk_list[b];
                    if (cands.size() < 2) continue;
                    for (size_t i = 0; i < cands.size() && !imp; ++i) {
                        int u = cands[i];
                        for (size_t j = i + 1; j < cands.size(); ++j) {
                            int wv = cands[j];
                            if (!((QUAD_NBR_MASK[u][wv >> 6] >> (wv & 63)) & 1ULL)) {
                                st.rem_v(b);
                                st.add_v(u);
                                st.add_v(wv);
                                st.greedy_fill(rng);
                                swaps12.fetch_add(1, std::memory_order_relaxed);
                                imp = true;
                                break;
                            }
                        }
                    }
                    if (imp) break;
                }
                if (imp) continue;

                // Try (1,1) plateau move with 82% prob, or melt 2..6 vertices
                if ((rng() % 100) < 82) {
                    std::vector<std::pair<int, int>> p11;
                    for (int b : st.S) for (int u : blk_list[b]) p11.emplace_back(b, u);
                    if (!p11.empty()) {
                        auto [b, u] = p11[rng() % p11.size()];
                        st.rem_v(b);
                        st.add_v(u);
                        st.greedy_fill(rng);
                        continue;
                    }
                }
                int nd = 2 + (int)(rng() % 5);
                if ((step % 250) == 249) nd = 8 + (int)(rng() % 9); // periodic deep melt
                for (int k = 0; k < nd && !st.S.empty(); ++k) {
                    int idx = (int)(rng() % st.S.size());
                    st.rem_v(st.S[idx]);
                }
                st.greedy_fill(rng);
            }

            // Dedup raw 108 sets and canonicalize
            std::sort(worker_108s.begin(), worker_108s.end());
            worker_108s.erase(std::unique(worker_108s.begin(), worker_108s.end()), worker_108s.end());
            std::vector<QuadCanon> cans;
            for (const auto& r : worker_108s) {
                std::vector<int> iv(r.begin(), r.end());
                cans.push_back(canonicalize_quad(iv));
            }
            std::lock_guard<std::mutex> lk(mtx);
            for (const auto& c : cans) {
                orbit_map[c.pts] = c.stab;
            }
            if ((w + 1) % 10 == 0 || w + 1 == num_workers) {
                std::cout << "  worker " << (w + 1) << "/" << num_workers
                          << " hits108=" << hits108.load()
                          << " distinct_orbits=" << orbit_map.size() << "\n" << std::flush;
            }
        }
    }

    auto dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "[SEARCH DONE] elapsed=" << std::fixed << std::setprecision(2) << dt
              << "s | best=" << best_found.load()
              << " | hits108=" << hits108.load()
              << " | swaps12=" << swaps12.load()
              << " | distinct_108_orbits=" << orbit_map.size() << "\n" << std::flush;

    // Analyze all distinct orbits in parallel
    std::vector<std::pair<std::vector<uint16_t>, int>> orb_vec(orbit_map.begin(), orbit_map.end());
    std::vector<OrbitRecord> recs(orb_vec.size());
    #pragma omp parallel for schedule(dynamic, 16)
    for (size_t i = 0; i < orb_vec.size(); ++i) {
        recs[i] = analyze_record(orb_vec[i].first, orb_vec[i].second);
    }

    std::map<int, int> stab_hist, max_band_hist, min_band_hist, cnt32_hist, cnt33_hist;
    std::map<int, int> max_slab_hist, max_tube_hist, ext32_hist, max_b10_hist;
    std::set<std::array<int, 7>> distinct_axis_profs;
    std::map<std::array<int, 7>, int> prof_occ_hist;
    int all_same = 0;

    for (const auto& r : recs) {
        stab_hist[r.stab]++;
        max_band_hist[r.max_band]++;
        min_band_hist[r.min_band]++;
        cnt32_hist[r.cnt32]++;
        cnt33_hist[r.cnt33]++;
        max_slab_hist[r.max_slab]++;
        max_tube_hist[r.max_tube]++;
        ext32_hist[r.extendable_32bands]++;
        max_b10_hist[r.max_band10s]++;
        if (r.all_axes_same_prof) all_same++;
        for (int ax = 0; ax < 4; ++ax) {
            distinct_axis_profs.insert(r.canon_profs[ax]);
            prof_occ_hist[r.canon_profs[ax]]++;
        }
    }

    // Save orbits (id, stab, 108 vertex indices)
    {
        std::ofstream ofs(out_orbits);
        for (size_t i = 0; i < recs.size(); ++i) {
            ofs << i << " " << recs[i].stab << " " << recs[i].max_band << " " << recs[i].cnt32;
            for (uint16_t v : recs[i].pts) ofs << " " << v;
            ofs << "\n";
        }
    }

    // Save JSON summary
    {
        auto dump_map = [](std::ostream& os, const std::map<int, int>& m) {
            os << "{";
            size_t k = 0;
            for (auto& kv : m) os << "\"" << kv.first << "\": " << kv.second << (++k < m.size() ? ", " : "");
            os << "}";
        };
        std::ofstream jfs(out_json);
        jfs << "{\n"
            << "  \"elapsed_sec\": " << dt << ",\n"
            << "  \"best_size\": " << best_found.load() << ",\n"
            << "  \"hits108\": " << hits108.load() << ",\n"
            << "  \"swaps12\": " << swaps12.load() << ",\n"
            << "  \"distinct_108_orbits\": " << recs.size() << ",\n"
            << "  \"all_4_axes_identical_profile\": " << all_same << ",\n"
            << "  \"distinct_1axis_canon_profiles\": " << distinct_axis_profs.size() << ",\n"
            << "  \"stab_hist\": "; dump_map(jfs, stab_hist); jfs << ",\n"
            << "  \"max_band_hist\": "; dump_map(jfs, max_band_hist); jfs << ",\n"
            << "  \"min_band_hist\": "; dump_map(jfs, min_band_hist); jfs << ",\n"
            << "  \"cnt32_hist\": "; dump_map(jfs, cnt32_hist); jfs << ",\n"
            << "  \"cnt33_hist\": "; dump_map(jfs, cnt33_hist); jfs << ",\n"
            << "  \"max_slab_hist\": "; dump_map(jfs, max_slab_hist); jfs << ",\n"
            << "  \"max_tube_hist\": "; dump_map(jfs, max_tube_hist); jfs << ",\n"
            << "  \"ext32_bands_hist\": "; dump_map(jfs, ext32_hist); jfs << ",\n"
            << "  \"max_b10_in_3d_band_hist\": "; dump_map(jfs, max_b10_hist); jfs << ",\n"
            << "  \"top_axis_profiles\": [\n";
        std::vector<std::pair<int, std::array<int, 7>>> vp;
        for (auto& kv : prof_occ_hist) vp.push_back({kv.second, kv.first});
        std::sort(vp.rbegin(), vp.rend());
        size_t lim = std::min<size_t>(20, vp.size());
        for (size_t i = 0; i < lim; ++i) {
            jfs << "    {\"count\": " << vp[i].first << ", \"profile\": [";
            for (int k = 0; k < 7; ++k) jfs << vp[i].second[k] << (k < 6 ? "," : "");
            jfs << "]}" << (i + 1 < lim ? "," : "") << "\n";
        }
        jfs << "  ]\n}\n";
    }
    std::cout << "Summary written to " << out_json << "\n";
    return 0;
}
