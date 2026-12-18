// Strike C1-A: Non-Constant, Non-Equivariant Twisted-Fiber Solver in C_7^5 = C_7^3 x C_7^2
// Bit-sliced uint64_t fiber masks (49 bits per fiber in C_7^2), exact pair-fiber exchange,
// and localized non-constant gauge-twist kicks (g(x), f(x)) in Aut(C_7^2).
// Strictly CPU-only (12 threads OpenMP), < 90s pre-flight probe.

#include <algorithm>
#include <array>
#include <chrono>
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

static constexpr int N3 = 343;
static constexpr int N2 = 49;
static constexpr uint64_t FULL49 = (1ULL << 49) - 1ULL;

static int nbr3[N3][26];
static int coord3[N3][3];
static int coord2[N2][2];
static uint64_t cnb2[N2];
static uint64_t nb2[N2];
static uint8_t aut2_perm[392][N2]; // |Aut(C_7^2)| = 2 * 14 * 14 = 392? Wait: D_7 has 14 elements -> 14*14*2 = 392!

static inline int id3(int a, int b, int c) { return (a * 7 + b) * 7 + c; }
static inline int id2(int a, int b) { return a * 7 + b; }

static void init_tables() {
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b)
            for (int c = 0; c < 7; ++c) {
                int u = id3(a, b, c);
                coord3[u][0] = a; coord3[u][1] = b; coord3[u][2] = c;
                int k = 0;
                for (int da = -1; da <= 1; ++da)
                    for (int db = -1; db <= 1; ++db)
                        for (int dc = -1; dc <= 1; ++dc) {
                            if (da == 0 && db == 0 && dc == 0) continue;
                            nbr3[u][k++] = id3((a + da + 7) % 7, (b + db + 7) % 7, (c + dc + 7) % 7);
                        }
            }
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b) {
            int u = id2(a, b);
            coord2[u][0] = a; coord2[u][1] = b;
            uint64_t m = 0;
            for (int da = -1; da <= 1; ++da)
                for (int db = -1; db <= 1; ++db)
                    m |= (1ULL << id2((a + da + 7) % 7, (b + db + 7) % 7));
            cnb2[u] = m;
            nb2[u] = m & ~(1ULL << u);
        }
    // Precompute all 392 automorphisms of C_7^2: swap in {0,1}, s0,s1 in {+1,-1}, t0,t1 in {0..6}
    int idx = 0;
    for (int sw = 0; sw < 2; ++sw)
        for (int s0 : {1, 6})
            for (int s1 : {1, 6})
                for (int t0 = 0; t0 < 7; ++t0)
                    for (int t1 = 0; t1 < 7; ++t1) {
                        for (int u = 0; u < N2; ++u) {
                            int x = coord2[u][0], y = coord2[u][1];
                            if (sw) std::swap(x, y);
                            int nx = (s0 * x + t0) % 7;
                            int ny = (s1 * y + t1) % 7;
                            aut2_perm[idx][u] = (uint8_t)id2(nx, ny);
                        }
                        ++idx;
                    }
}

static inline uint64_t closed_nb_mask(uint64_t F) {
    uint64_t m = 0;
    while (F) {
        int u = __builtin_ctzll(F);
        F &= F - 1;
        m |= cnb2[u];
    }
    return m;
}

static inline uint64_t apply_aut2(uint64_t F, int aut_id) {
    uint64_t out = 0;
    const uint8_t* p = aut2_perm[aut_id];
    while (F) {
        int u = __builtin_ctzll(F);
        F &= F - 1;
        out |= (1ULL << p[u]);
    }
    return out;
}

// Fast exact MIS on a bitmask subset of C_7^2 (usually small, <= 20 bits, max 49 bits -> MIS <= 10)
struct MISFinder {
    int best_sz;
    uint64_t best_mask;
    uint32_t tie_count;
    uint64_t rng_state;

    inline uint64_t next_rng() {
        uint64_t z = (rng_state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    void dfs(uint64_t cand, uint64_t cur, int cur_sz) {
        if (!cand) {
            if (cur_sz > best_sz) {
                best_sz = cur_sz;
                best_mask = cur;
                tie_count = 1;
            } else if (cur_sz == best_sz) {
                ++tie_count;
                if ((next_rng() % tie_count) == 0) best_mask = cur;
            }
            return;
        }
        int rem = __builtin_popcountll(cand);
        if (cur_sz + rem < best_sz) return;
        // Pick lowest bit
        int u = __builtin_ctzll(cand);
        uint64_t bit = 1ULL << u;
        uint64_t rest = cand & ~bit;
        // If u has no neighbors in rest, it's always optimal to include u!
        if ((rest & nb2[u]) == 0) {
            dfs(rest, cur | bit, cur_sz + 1);
            return;
        }
        // Branch 1: include u
        dfs(cand & ~cnb2[u], cur | bit, cur_sz + 1);
        // Branch 2: exclude u
        dfs(rest, cur, cur_sz);
    }

    uint64_t solve(uint64_t avail, int& out_sz) {
        best_sz = 0;
        best_mask = 0;
        tie_count = 1;
        dfs(avail, 0ULL, 0);
        out_sz = best_sz;
        return best_mask;
    }

    // Enumerate up to max_enum maximal independent sets inside avail (for exact pair-fiber exchange)
    void enum_is(uint64_t cand, uint64_t cur, std::vector<uint64_t>& out, int max_enum) {
        if ((int)out.size() >= max_enum) return;
        if (!cand) {
            out.push_back(cur);
            return;
        }
        int u = __builtin_ctzll(cand);
        uint64_t bit = 1ULL << u;
        uint64_t rest = cand & ~bit;
        if ((rest & nb2[u]) == 0) {
            enum_is(rest, cur | bit, out, max_enum);
            return;
        }
        enum_is(cand & ~cnb2[u], cur | bit, out, max_enum);
        enum_is(rest, cur, out, max_enum);
    }
};

struct State {
    uint64_t F[N3];
    uint64_t NBF[N3];
    int total;

    void clear() {
        std::memset(F, 0, sizeof(F));
        std::memset(NBF, 0, sizeof(NBF));
        total = 0;
    }

    inline void set_fiber(int x, uint64_t mask) {
        total -= __builtin_popcountll(F[x]);
        F[x] = mask;
        NBF[x] = closed_nb_mask(mask);
        total += __builtin_popcountll(mask);
    }

    inline uint64_t avail_at(int x) const {
        uint64_t blk = 0;
        for (int i = 0; i < 26; ++i) blk |= NBF[nbr3[x][i]];
        return FULL49 & ~blk;
    }

    inline uint64_t avail_excl(int x, int excl) const {
        uint64_t blk = 0;
        for (int i = 0; i < 26; ++i) {
            int nb = nbr3[x][i];
            if (nb != excl) blk |= NBF[nb];
        }
        return FULL49 & ~blk;
    }

    bool verify() const {
        int tot = 0;
        for (int x = 0; x < N3; ++x) {
            uint64_t m = F[x];
            tot += __builtin_popcountll(m);
            // Internal independence in C_7^2
            uint64_t t = m;
            while (t) {
                int u = __builtin_ctzll(t);
                t &= t - 1;
                if (m & nb2[u]) return false;
            }
            // Cross-fiber independence
            uint64_t c = closed_nb_mask(m);
            for (int i = 0; i < 26; ++i) {
                if (c & F[nbr3[x][i]]) return false;
            }
        }
        return tot == total;
    }
};

static void greedy_refill(State& st, MISFinder& mf, std::mt19937_64& rng) {
    int order[N3];
    std::iota(order, order + N3, 0);
    std::shuffle(order, order + N3, rng);
    for (int idx = 0; idx < N3; ++idx) {
        int x = order[idx];
        uint64_t av = st.avail_at(x);
        if (!av) continue;
        // If current F[x] can be expanded or replaced by strictly larger MIS
        int cur_sz = __builtin_popcountll(st.F[x]);
        if (__builtin_popcountll(av) <= cur_sz) continue;
        int best_sz = 0;
        uint64_t m = mf.solve(av, best_sz);
        if (best_sz > cur_sz) {
            st.set_fiber(x, m);
        }
    }
}

// Peel conflicts after a non-constant gauge twist on a subset of base vertices
static void peel_conflicts(State& st, std::mt19937_64& rng) {
    // Remove individual conflicting elements (x, u) with highest conflict degree until independent
    while (true) {
        int worst_x = -1, worst_u = -1, worst_deg = 0;
        uint32_t ties = 0;
        for (int x = 0; x < N3; ++x) {
            uint64_t fx = st.F[x];
            if (!fx) continue;
            // Collect neighbor fibers mask
            uint64_t nb_any = 0;
            for (int i = 0; i < 26; ++i) nb_any |= st.NBF[nbr3[x][i]];
            // Check internal + external conflicts
            uint64_t t = fx;
            while (t) {
                int u = __builtin_ctzll(t);
                t &= t - 1;
                int deg = __builtin_popcountll(fx & nb2[u]);
                if (nb_any & (1ULL << u)) {
                    uint64_t cu = cnb2[u];
                    for (int i = 0; i < 26; ++i) {
                        uint64_t hit = cu & st.F[nbr3[x][i]];
                        if (hit) deg += __builtin_popcountll(hit);
                    }
                }
                if (deg > worst_deg) {
                    worst_deg = deg;
                    worst_x = x; worst_u = u;
                    ties = 1;
                } else if (deg == worst_deg && deg > 0) {
                    ++ties;
                    if ((rng() % ties) == 0) { worst_x = x; worst_u = u; }
                }
            }
        }
        if (worst_deg == 0) break;
        st.set_fiber(worst_x, st.F[worst_x] & ~(1ULL << worst_u));
    }
}

// Exact pair-fiber exchange on adjacent (x, y) in C_7^3: allows delta >= -slack
static bool pair_fiber_step(State& st, int x, int y, MISFinder& mf, std::mt19937_64& rng, double T) {
    uint64_t avx = st.avail_excl(x, y);
    uint64_t avy = st.avail_excl(y, x);
    int cur = __builtin_popcountll(st.F[x]) + __builtin_popcountll(st.F[y]);
    if (__builtin_popcountll(avx) > 16 || __builtin_popcountll(avy) > 16) return false;

    std::vector<uint64_t> lx, ly;
    lx.reserve(64); ly.reserve(64);
    mf.enum_is(avx, 0ULL, lx, 64);
    mf.enum_is(avy, 0ULL, ly, 64);
    if (lx.empty()) lx.push_back(0ULL);
    if (ly.empty()) ly.push_back(0ULL);
    // Also add empty and singletons if helpful? Maximal IS in avx + subsets of size 1
    // Actually optimal pair might use a NON-maximal IS in avx to leave room for avy!
    // Add all singletons of avx and avy, plus 0!
    lx.push_back(0ULL);
    {
        uint64_t t = avx;
        while (t) { int u = __builtin_ctzll(t); t &= t - 1; lx.push_back(1ULL << u); }
    }
    ly.push_back(0ULL);
    {
        uint64_t t = avy;
        while (t) { int u = __builtin_ctzll(t); t &= t - 1; ly.push_back(1ULL << u); }
    }

    int best_s = -1;
    uint64_t best_fx = st.F[x], best_fy = st.F[y];
    uint32_t ties = 0;
    for (uint64_t fx : lx) {
        int sx = __builtin_popcountll(fx);
        uint64_t cfx = closed_nb_mask(fx);
        for (uint64_t fy : ly) {
            if (cfx & fy) continue;
            int s = sx + __builtin_popcountll(fy);
            if (s > best_s) {
                best_s = s;
                best_fx = fx; best_fy = fy;
                ties = 1;
            } else if (s == best_s) {
                ++ties;
                if ((rng() % ties) == 0) { best_fx = fx; best_fy = fy; }
            }
        }
    }
    if (best_s < 0) return false;
    int delta = best_s - cur;
    if (delta > 0 || (delta == 0 && (best_fx != st.F[x] || best_fy != st.F[y])) ||
        (delta < 0 && T > 1e-6 && std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(delta / T))) {
        st.set_fiber(x, best_fx);
        st.set_fiber(y, best_fy);
        return true;
    }
    return false;
}

// Single-vertex-level 1-conflict swap in 5D (represented in 3+2 fiber masks!)
// Fast exact check: for each (x, u) not in F[x], count how many elements in N_5[(x,u)] are active!
// If 0 -> add (+1)! If 1 -> plateau (1,1)-swap!
static int fast_11_and_add_pass(State& st, std::mt19937_64& rng, bool do_plateaus, int max_plateaus) {
    int gains = 0;
    int order[N3];
    std::iota(order, order + N3, 0);
    std::shuffle(order, order + N3, rng);
    int plat = 0;
    for (int idx = 0; idx < N3; ++idx) {
        int x = order[idx];
        uint64_t fx = st.F[x];
        // Check all 49 positions u in C_7^2
        // First fast check: any free u?
        uint64_t av = st.avail_at(x) & ~closed_nb_mask(fx);
        if (av) {
            while (av) {
                int u = __builtin_ctzll(av);
                st.set_fiber(x, st.F[x] | (1ULL << u));
                ++gains;
                av = st.avail_at(x) & ~closed_nb_mask(st.F[x]);
            }
            continue;
        }
        if (!do_plateaus || plat >= max_plateaus) continue;
        // Find a (1,1) swap: (x, u) with exactly 1 conflict in N[(x,u)]
        int start_u = rng() % N2;
        for (int k = 0; k < N2; ++k) {
            int u = (start_u + k) % N2;
            if (fx & (1ULL << u)) continue;
            uint64_t cu = cnb2[u];
            int hit_x = -1, hit_u = -1, cnt = 0;
            uint64_t h0 = fx & cu;
            if (h0) {
                cnt += __builtin_popcountll(h0);
                if (cnt > 1) continue;
                hit_x = x; hit_u = __builtin_ctzll(h0);
            }
            for (int i = 0; i < 26 && cnt <= 1; ++i) {
                int nb = nbr3[x][i];
                uint64_t h = st.F[nb] & cu;
                if (h) {
                    cnt += __builtin_popcountll(h);
                    if (cnt > 1) break;
                    hit_x = nb; hit_u = __builtin_ctzll(h);
                }
            }
            if (cnt == 1) {
                // Execute (1,1)-swap!
                st.set_fiber(hit_x, st.F[hit_x] & ~(1ULL << hit_u));
                st.set_fiber(x, st.F[x] | (1ULL << u));
                ++plat;
                // Immediately check if removing (hit_x, hit_u) opened a free +1 near hit_x!
                for (int i = 0; i < 26; ++i) {
                    int z = nbr3[hit_x][i];
                    uint64_t avz = st.avail_at(z) & ~closed_nb_mask(st.F[z]);
                    if (avz) {
                        int v = __builtin_ctzll(avz);
                        st.set_fiber(z, st.F[z] | (1ULL << v));
                        ++gains;
                    }
                }
                {
                    uint64_t avz = st.avail_at(hit_x) & ~closed_nb_mask(st.F[hit_x]);
                    if (avz) {
                        int v = __builtin_ctzll(avz);
                        st.set_fiber(hit_x, st.F[hit_x] | (1ULL << v));
                        ++gains;
                    }
                }
                break;
            }
        }
    }
    return gains;
}

// Non-constant gauge twist kick on a 1D/2D fiber slice or spatial ball!
static void nonconstant_gauge_kick(State& st, MISFinder& mf, std::mt19937_64& rng, int mode) {
    if (mode == 0) {
        // Non-constant slice twist: pick axis ax in {0,1,2} and 2 adjacent slices s, s+1 (mod 7)
        // Twist each fiber x in slice by a NON-CONSTANT aut(x) = linear+quadratic function of coords!
        int ax = rng() % 3;
        int s0 = rng() % 7;
        int n_slices = 1 + (rng() % 2);
        int a1 = rng() % 7, a2 = rng() % 7, b1 = rng() % 7, b2 = rng() % 7;
        int q1 = rng() % 7, q2 = rng() % 7;
        int base_sw = rng() % 2;
        int base_s0 = (rng() % 2) ? 1 : 6;
        int base_s1 = (rng() % 2) ? 1 : 6;
        for (int x = 0; x < N3; ++x) {
            int cx = coord3[x][ax];
            bool hit = false;
            for (int ds = 0; ds < n_slices; ++ds) if (cx == (s0 + ds) % 7) hit = true;
            if (!hit) continue;
            int u1 = coord3[x][(ax + 1) % 3];
            int u2 = coord3[x][(ax + 2) % 3];
            int t0 = (a1 * u1 + a2 * u2 + q1 * u1 * u2) % 7;
            int t1 = (b1 * u1 + b2 * u2 + q2 * u1 * u1) % 7;
            int sw = (base_sw + ((u1 + u2) & 1)) & 1;
            int s0_idx = (base_s0 == 1) ? 0 : 1;
            int s1_idx = (base_s1 == 1) ? 0 : 1;
            int aut_id = ((((sw * 2 + s0_idx) * 2 + s1_idx) * 7 + t0) * 7 + t1);
            st.set_fiber(x, apply_aut2(st.F[x], aut_id));
        }
        peel_conflicts(st, rng);
        greedy_refill(st, mf, rng);
    } else if (mode == 1) {
        // Localized cluster ruin + random twisted seed in C_7^3 ball
        int center = rng() % N3;
        int k = 4 + (rng() % 10);
        std::vector<int> cluster;
        cluster.push_back(center);
        for (int i = 0; i < k; ++i) {
            cluster.push_back(nbr3[center][rng() % 26]);
        }
        for (int x : cluster) st.set_fiber(x, 0ULL);
        // Refill cluster with exact MIS in random order
        std::shuffle(cluster.begin(), cluster.end(), rng);
        for (int x : cluster) {
            uint64_t av = st.avail_at(x);
            if (av) {
                int sz = 0;
                st.set_fiber(x, mf.solve(av, sz));
            }
        }
        greedy_refill(st, mf, rng);
    } else {
        // Fiber-bundle shatter: randomly clear 10..20% of fibers and rebuild with exact MIS
        int pct = 10 + (rng() % 15);
        for (int x = 0; x < N3; ++x) {
            if ((int)(rng() % 100) < pct) st.set_fiber(x, 0ULL);
        }
        greedy_refill(st, mf, rng);
    }
}

struct WorkerResult {
    int restart_id;
    int init_mode;
    int best_size;
    uint64_t best_F[N3];
    long long steps;
};

int main(int argc, char** argv) {
    init_tables();
    int n_restarts = 48;
    double sec_per_restart = 8.0; // 48 restarts / 12 threads * 8s = ~32s wall!
    if (argc >= 2) n_restarts = std::atoi(argv[1]);
    if (argc >= 3) sec_per_restart = std::atof(argv[2]);

    auto t_global0 = std::chrono::steady_clock::now();
    std::vector<WorkerResult> results(n_restarts);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int r = 0; r < n_restarts; ++r) {
        std::mt19937_64 rng(0xC75F1BEEULL ^ (uint64_t)(r + 1) * 0x9e3779b97f4a7c15ULL);
        MISFinder mf;
        mf.rng_state = rng();

        State st;
        st.clear();
        int init_mode = r % 3;

        if (init_mode == 0) {
            // Pure cold non-constant nonlinear twisted function graph C_7^3 -> C_7^2
            int c[12];
            for (int i = 0; i < 12; ++i) c[i] = rng() % 7;
            for (int x = 0; x < N3; ++x) {
                int a = coord3[x][0], b = coord3[x][1], d = coord3[x][2];
                int u = (c[0]*a + c[1]*b + c[2]*d + c[3]*a*b + c[4]*b*d + c[5]*a*a) % 7;
                int v = (c[6]*a + c[7]*b + c[8]*d + c[9]*a*d + c[10]*b*b + c[11]*d*d) % 7;
                st.set_fiber(x, 1ULL << id2(u, v));
            }
            peel_conflicts(st, rng);
            greedy_refill(st, mf, rng);
        } else if (init_mode == 1) {
            // Pure cold random greedy MIS fiber-by-fiber
            greedy_refill(st, mf, rng);
        } else {
            // Non-constant piecewise-twisted 2-layer seed
            int a1 = 1 + rng()%6, a2 = 1 + rng()%6, a3 = 1 + rng()%6;
            int b1 = 1 + rng()%6, b2 = 1 + rng()%6, b3 = 1 + rng()%6;
            for (int x = 0; x < N3; ++x) {
                int a = coord3[x][0], b = coord3[x][1], d = coord3[x][2];
                int phase = (a + 2*b + 3*d) % 7;
                int u = (phase < 4) ? ((a1*a + a2*b + a3*d) % 7) : ((b1*a + b2*b + b3*d + 3) % 7);
                int v = (phase < 4) ? ((b1*a + a3*b + a2*d) % 7) : ((a2*a + b3*b + a1*d + 2) % 7);
                st.set_fiber(x, 1ULL << id2(u, v));
            }
            peel_conflicts(st, rng);
            greedy_refill(st, mf, rng);
        }

        int best_sz = st.total;
        uint64_t best_F[N3];
        std::memcpy(best_F, st.F, sizeof(best_F));

        auto t0 = std::chrono::steady_clock::now();
        long long steps = 0;
        int stag = 0;
        while (true) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (el >= sec_per_restart) break;

            // Phase 1: Fast (1,1)-plateau + free-add burst (5D exact local polish!)
            for (int p = 0; p < 6; ++p) {
                fast_11_and_add_pass(st, rng, true, 40);
                ++steps;
            }
            // Phase 2: Exact pair-fiber exchanges on 40 random adjacent pairs in C_7^3
            double T = 0.25 * (1.0 - el / sec_per_restart);
            for (int p = 0; p < 40; ++p) {
                int x = rng() % N3;
                int y = nbr3[x][rng() % 26];
                pair_fiber_step(st, x, y, mf, rng, T);
                ++steps;
            }
            fast_11_and_add_pass(st, rng, true, 60);

            if (st.total > best_sz) {
                best_sz = st.total;
                std::memcpy(best_F, st.F, sizeof(best_F));
                stag = 0;
            } else {
                ++stag;
            }

            if (stag >= 18) {
                // Reload from best 50% of the time, then apply non-constant gauge kick!
                if ((rng() & 1) && st.total < best_sz - 2) {
                    st.clear();
                    for (int x = 0; x < N3; ++x) st.set_fiber(x, best_F[x]);
                }
                int kmode = rng() % 3;
                nonconstant_gauge_kick(st, mf, rng, kmode);
                stag = 0;
            }
        }

        // Verify best
        State chk;
        chk.clear();
        for (int x = 0; x < N3; ++x) chk.set_fiber(x, best_F[x]);
        if (!chk.verify()) {
            std::fprintf(stderr, "VERIFY FAILED restart %d!\n", r);
            std::exit(1);
        }

        results[r].restart_id = r;
        results[r].init_mode = init_mode;
        results[r].best_size = best_sz;
        std::memcpy(results[r].best_F, best_F, sizeof(best_F));
        results[r].steps = steps;
    }

    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_global0).count();
    int global_best = 0;
    int cnt365 = 0, cnt366 = 0, cnt367 = 0, cnt368 = 0;
    long long tot_steps = 0;
    for (const auto& wr : results) {
        tot_steps += wr.steps;
        if (wr.best_size > global_best) global_best = wr.best_size;
        if (wr.best_size >= 365) ++cnt365;
        if (wr.best_size >= 366) ++cnt366;
        if (wr.best_size >= 367) ++cnt367;
        if (wr.best_size >= 368) ++cnt368;
    }
    std::printf("Strike C1-A (d=5 3+2 bit-sliced twisted fibers): %d restarts in %.2fs (%lld steps), global_best=%d, >=365:%d, >=366:%d, >=367:%d, >=368:%d\n",
                n_restarts, wall, tot_steps, global_best, cnt365, cnt366, cnt367, cnt368);

    // Save all restarts with best_size >= max(365, global_best - 2) to JSON
    int thresh = std::max(364, global_best - 2);
    std::ofstream ofs("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/strike_c1a_d5_twisted_fibers_out.json");
    ofs << "{\n  \"elapsed_sec\": " << wall
        << ",\n  \"n_restarts\": " << n_restarts
        << ",\n  \"global_best\": " << global_best
        << ",\n  \"counts\": {\"ge365\": " << cnt365 << ", \"ge366\": " << cnt366 << ", \"ge367\": " << cnt367 << ", \"ge368\": " << cnt368 << "}"
        << ",\n  \"witnesses\": [\n";
    bool first_w = true;
    for (const auto& wr : results) {
        if (wr.best_size < thresh) continue;
        if (!first_w) ofs << ",\n";
        first_w = false;
        ofs << "    {\"restart\": " << wr.restart_id << ", \"init_mode\": " << wr.init_mode
            << ", \"size\": " << wr.best_size << ", \"vertices\": [";
        bool first_v = true;
        for (int x = 0; x < N3; ++x) {
            uint64_t m = wr.best_F[x];
            while (m) {
                int u = __builtin_ctzll(m);
                m &= m - 1;
                if (!first_v) ofs << ",";
                first_v = false;
                ofs << "[" << coord3[x][0] << "," << coord3[x][1] << "," << coord3[x][2]
                    << "," << coord2[u][0] << "," << coord2[u][1] << "]";
            }
        }
        ofs << "]}";
    }
    ofs << "\n  ]\n}\n";
    ofs.close();
    return 0;
}
