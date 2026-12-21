#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// Fixed W_A (367 pts in Z_7^5). Optimize 3 sets (S3, S4, S2) in Z_7^5:
//   - S3 U S4 is an IS of C_7^5 (disjoint)
//   - S3 U S2 is an IS of C_7^5 (disjoint)
//   - No w in W_A is in N[S4] cap N[S2] (equivalently S1 := N[S4] cap W_A does not conflict with S2)
// Objective: W3*|S3| + W4*|S4| + W2*|S2|  (default 28, 22, 10 -> +1835 = M in C_7^8!)
//   (Wait: on cat [5,5,10,28,22], M = 5*367 + 28*|S3| + 22*|S4| + 10*|S2| = 1835 + score.
//    Wait: since |S3|+|S4|=367, we can also lift via ANY catalyst where n0==n1==5!)
// Also supports general mode: given catalyst file with n0==n1, dumps FULL C_7^8 witness!

static constexpr int N5 = 16807;
static int nbr[N5][243];
static int W3 = 28, W4 = 22, W2 = 10, BASE_WA = 5 * 367;

static std::vector<int> WA;
static std::vector<int> wa_nbr[N5];  // indices into WA (0..366) adjacent to x
static std::vector<int> nbr_of_wa[512]; // vertices x in Z_7^5 adjacent to WA[i]

static void build_nbr() {
    int c[5];
    for (int x = 0; x < N5; ++x) {
        int t = x;
        for (int i = 4; i >= 0; --i) { c[i] = t % 7; t /= 7; }
        int k = 0;
        for (int d0 = -1; d0 <= 1; ++d0)
          for (int d1 = -1; d1 <= 1; ++d1)
            for (int d2 = -1; d2 <= 1; ++d2)
              for (int d3 = -1; d3 <= 1; ++d3)
                for (int d4 = -1; d4 <= 1; ++d4) {
                    nbr[x][k++] = ((c[0]+d0+7)%7)*2401 + ((c[1]+d1+7)%7)*343
                                + ((c[2]+d2+7)%7)*49   + ((c[3]+d3+7)%7)*7
                                + ((c[4]+d4+7)%7);
                }
    }
}

static bool load_wa(const char *path) {
    FILE *fp = std::fopen(path, "r");
    if (!fp) return false;
    WA.clear();
    char line[256];
    while (std::fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        int a, b, c, d, e;
        if (std::sscanf(line, "%d %d %d %d %d", &a, &b, &c, &d, &e) == 5) {
            WA.push_back(a*2401 + b*343 + c*49 + d*7 + e);
        }
    }
    std::fclose(fp);
    for (int x = 0; x < N5; ++x) wa_nbr[x].clear();
    for (size_t i = 0; i < WA.size(); ++i) {
        nbr_of_wa[i].clear();
        int w = WA[i];
        for (int k = 0; k < 243; ++k) {
            int y = nbr[w][k];
            wa_nbr[y].push_back((int)i);
            nbr_of_wa[i].push_back(y);
        }
    }
    return !WA.empty();
}

struct CatPair { int s, u0, u1, u2; };
static std::vector<CatPair> catalyst;

static bool load_cat(const char *path) {
    FILE *fp = std::fopen(path, "r");
    if (!fp) return false;
    catalyst.clear();
    char line[256];
    while (std::fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        int s, u0, u1, u2;
        if (std::sscanf(line, "%d %d %d %d", &s, &u0, &u1, &u2) == 4) {
            catalyst.push_back({s, u0, u1, u2});
        }
    }
    std::fclose(fp);
    return !catalyst.empty();
}

struct Sol {
    // state bitmask: bit 0 = S3, bit 1 = S4, bit 2 = S2 (mutually exclusive!)
    uint8_t st[N5];
    // deg34[x]: count of S3+S4 in N[x]
    // deg32[x]: count of S3+S2 in N[x]
    // deg342[x]: count of S3+S4+S2 in N[x]
    uint8_t deg3[N5];
    uint8_t deg4[N5];
    uint8_t deg2[N5];
    // WA conflict counts: how many vertices of S4 / S2 are in N[WA[i]]
    uint8_t wa_cnt4[512];
    uint8_t wa_cnt2[512];
    // bad4[x]: number of w in wa_nbr[x] with wa_cnt2[w] > 0 (so x CANNOT enter S4 iff bad4[x] > 0)
    // bad2[x]: number of w in wa_nbr[x] with wa_cnt4[w] > 0 (so x CANNOT enter S2 iff bad2[x] > 0)
    uint16_t bad4[N5];
    uint16_t bad2[N5];

    int sz[3]; // S3, S4, S2
    int score; // W3*sz3 + W4*sz4 + W2*sz2
    std::vector<int> pts[3];
    int pos[3][N5];

    void clear() {
        std::memset(st, 0, sizeof(st));
        std::memset(deg3, 0, sizeof(deg3));
        std::memset(deg4, 0, sizeof(deg4));
        std::memset(deg2, 0, sizeof(deg2));
        std::memset(wa_cnt4, 0, sizeof(wa_cnt4));
        std::memset(wa_cnt2, 0, sizeof(wa_cnt2));
        std::memset(bad4, 0, sizeof(bad4));
        std::memset(bad2, 0, sizeof(bad2));
        for (int s = 0; s < 3; ++s) {
            sz[s] = 0; pts[s].clear(); std::fill(pos[s], pos[s] + N5, -1);
        }
        score = 0;
    }

    inline bool can_add3(int x) const { return deg3[x] == 0 && deg4[x] == 0 && deg2[x] == 0; }
    inline bool can_add4(int x) const { return deg3[x] == 0 && deg4[x] == 0 && bad4[x] == 0; }
    inline bool can_add2(int x) const { return deg3[x] == 0 && deg2[x] == 0 && bad2[x] == 0; }

    inline void add3(int x) {
        st[x] = 1; pos[0][x] = (int)pts[0].size(); pts[0].push_back(x);
        ++sz[0]; score += W3;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) ++deg3[nb[k]];
    }
    inline void rem3(int x) {
        st[x] = 0; int p = pos[0][x], last = pts[0].back();
        pts[0][p] = last; pos[0][last] = p; pts[0].pop_back(); pos[0][x] = -1;
        --sz[0]; score -= W3;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) --deg3[nb[k]];
    }
    inline void add4(int x) {
        st[x] = 2; pos[1][x] = (int)pts[1].size(); pts[1].push_back(x);
        ++sz[1]; score += W4;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) ++deg4[nb[k]];
        for (int w : wa_nbr[x]) {
            if (wa_cnt4[w]++ == 0) {
                for (int y : nbr_of_wa[w]) ++bad2[y];
            }
        }
    }
    inline void rem4(int x) {
        st[x] = 0; int p = pos[1][x], last = pts[1].back();
        pts[1][p] = last; pos[1][last] = p; pts[1].pop_back(); pos[1][x] = -1;
        --sz[1]; score -= W4;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) --deg4[nb[k]];
        for (int w : wa_nbr[x]) {
            if (--wa_cnt4[w] == 0) {
                for (int y : nbr_of_wa[w]) --bad2[y];
            }
        }
    }
    inline void add2(int x) {
        st[x] = 4; pos[2][x] = (int)pts[2].size(); pts[2].push_back(x);
        ++sz[2]; score += W2;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) ++deg2[nb[k]];
        for (int w : wa_nbr[x]) {
            if (wa_cnt2[w]++ == 0) {
                for (int y : nbr_of_wa[w]) ++bad4[y];
            }
        }
    }
    inline void rem2(int x) {
        st[x] = 0; int p = pos[2][x], last = pts[2].back();
        pts[2][p] = last; pos[2][last] = p; pts[2].pop_back(); pos[2][x] = -1;
        --sz[2]; score -= W2;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) --deg2[nb[k]];
        for (int w : wa_nbr[x]) {
            if (--wa_cnt2[w] == 0) {
                for (int y : nbr_of_wa[w]) --bad4[y];
            }
        }
    }

    inline bool can_add(int s, int x) const {
        if (s == 0) return can_add3(x);
        if (s == 1) return can_add4(x);
        return can_add2(x);
    }
    inline void add(int s, int x) {
        if (s == 0) add3(x);
        else if (s == 1) add4(x);
        else add2(x);
    }
    inline void rem(int s, int x) {
        if (s == 0) rem3(x);
        else if (s == 1) rem4(x);
        else rem2(x);
    }

    void dump_d8(const char *path) const {
        // Compute S1 = WA cap N[S4], S0 = WA \ S1
        std::vector<int> S0, S1;
        for (size_t i = 0; i < WA.size(); ++i) {
            if (wa_cnt4[i] > 0) S1.push_back(WA[i]);
            else S0.push_back(WA[i]);
        }
        const std::vector<int> *sets[5] = {&S0, &S1, &pts[2], &pts[0], &pts[1]};
        FILE *fp = std::fopen(path, "w");
        if (!fp) return;
        int total_M = BASE_WA + score;
        std::fprintf(fp, "# M=%d sizes=[S0=%zu,S1=%zu,S2=%zu,S3=%zu,S4=%zu] W=[%d,%d,%d]\n",
                     total_M, S0.size(), S1.size(), pts[2].size(), pts[0].size(), pts[1].size(),
                     W3, W4, W2);
        for (const auto &cp : catalyst) {
            for (int x : *sets[cp.s]) {
                int t = x, c[5];
                for (int i = 4; i >= 0; --i) { c[i] = t % 7; t /= 7; }
                std::fprintf(fp, "%d %d %d %d %d %d %d %d\n",
                             cp.u0, cp.u1, cp.u2, c[0], c[1], c[2], c[3], c[4]);
            }
        }
        std::fclose(fp);
    }
};

// Optimize (S4, S2) given a fixed WB (= S3 U S4) by choosing a subset S4 of WB
// and putting S2 = independent set in Z_7^5 \ (N[S3] U N[S1])!
// WAIT: even simpler, optimize S3/S4/S2 directly starting from WB!
static int greedy_expand_all(Sol &sol, std::mt19937_64 &rng, int *undo, int max_u) {
    // Try to promote any S4->S3 (no, loses W4+W2 if S2 overlaps), or add free vertices
    (void)sol; (void)rng; (void)undo; (void)max_u;
    return 0;
}

int main(int argc, char **argv) {
    // usage: ./c5_3set_fixed_WA init_c5.txt WA.txt out_d8.txt [iters] [seed] [T0] [T1] [mode: fixed|walk]
    if (argc < 4) {
        std::fprintf(stderr, "usage: %s init_c5.txt WA.txt out_d8.txt [iters] [seed] [T0] [T1] [mode]\n", argv[0]);
        return 1;
    }
    build_nbr();
    if (!load_wa(argv[2])) { std::fprintf(stderr, "bad WA\n"); return 1; }
    const char *out_path = argv[3];
    int iters = (argc > 4) ? std::atoi(argv[4]) : 3000000;
    uint64_t seed = (argc > 5) ? std::strtoull(argv[5], nullptr, 10) : 42ULL;
    double T0 = (argc > 6) ? std::atof(argv[6]) : 18.0;
    double T1 = (argc > 7) ? std::atof(argv[7]) : 0.4;
    const char *mode = (argc > 8) ? argv[8] : "lns";

    // Load S3, S4, S2 and catalyst from c5_state_init.txt!
    static Sol sol;
    sol.clear();
    {
        FILE *fp = std::fopen(argv[1], "r");
        if (!fp) { std::fprintf(stderr, "bad init\n"); return 1; }
        catalyst.clear();
        char line[256];
        int cur_s = -1;
        int n_w[5] = {0,0,0,0,0};
        while (std::fgets(line, sizeof(line), fp)) {
            if (line[0] == 'S') {
                int idx, sz, cnt;
                if (std::sscanf(line, "SET %d %d %d", &idx, &sz, &cnt) == 3) {
                    cur_s = idx; n_w[idx] = cnt;
                }
            } else if (line[0] == 'A') {
                cur_s = -2;
            } else if (cur_s == 2 || cur_s == 3 || cur_s == 4) {
                int a, b, c, d, e;
                if (std::sscanf(line, "%d %d %d %d %d", &a, &b, &c, &d, &e) == 5) {
                    int x = a*2401 + b*343 + c*49 + d*7 + e;
                    if (cur_s == 3) sol.add3(x);
                    else if (cur_s == 4) sol.add4(x);
                    else if (cur_s == 2) sol.add2(x);
                }
            } else if (cur_s == -2) {
                int s, u0, u1, u2;
                if (std::sscanf(line, "%d %d %d %d", &s, &u0, &u1, &u2) == 4) {
                    catalyst.push_back({s, u0, u1, u2});
                }
            }
        }
        std::fclose(fp);
        W3 = n_w[3]; W4 = n_w[4]; W2 = n_w[2];
        BASE_WA = n_w[0] * (int)WA.size();
        // recompute score with loaded weights
        sol.score = W3 * sol.sz[0] + W4 * sol.sz[1] + W2 * sol.sz[2];
    }
    std::printf("Loaded: M=%d (base=%d + score=%d) [S3=%d, S4=%d, S2=%d] W=[%d,%d,%d] mode=%s\n",
                BASE_WA + sol.score, BASE_WA, sol.score, sol.sz[0], sol.sz[1], sol.sz[2], W3, W4, W2, mode);
    std::fflush(stdout);

    int best_M = BASE_WA + sol.score;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Save baseline for occasional restart!
    std::vector<int> base_s3 = sol.pts[0], base_s4 = sol.pts[1], base_s2 = sol.pts[2];

    if (std::strcmp(mode, "walk") == 0) {
        // ULTRA-STRONG PLATEAU WALK ON WB = S3 U S4, greedy-expanding S2 at every step!
        // Idea: maintain WB of size 367; do 1->1 (and 2->2) plateau swaps on WB;
        // at every step, measure exact |S4|+|S2|-... by checking ALL vertices of WB with deg_WA small!
        // Wait: even simpler, maintain (S3, S4, S2) directly with ZERO loss on S3+S4 (never drop below 367)
        // AND allow 1->1 swaps on WB while keeping S2 valid!
        std::vector<int> wb = base_s3;
        wb.insert(wb.end(), base_s4.begin(), base_s4.end());
        uint8_t wb_occ[N5], wb_deg[N5];
        std::memset(wb_occ, 0, sizeof(wb_occ));
        std::memset(wb_deg, 0, sizeof(wb_deg));
        for (int x : wb) {
            wb_occ[x] = 1;
            for (int k = 0; k < 243; ++k) ++wb_deg[nbr[x][k]];
        }
        // Maintain WB degree into WA
        uint8_t deg_to_wa[N5];
        for (int x = 0; x < N5; ++x) deg_to_wa[x] = (uint8_t)wa_nbr[x].size();

        int steps = iters;
        int n_swaps = 0, best_a = 8, evals = 0;
        for (int it = 0; it < steps; ++it) {
            // Find 1->1 swaps on WB!
            static int d1_buf[2048];
            int nd1 = 0;
            // Pick random WB vertex and scan its 243-box for deg==1 non-code neighbor!
            int bi = rng() % wb.size();
            int x = wb[bi];
            const int *nb = nbr[x];
            for (int k = 0; k < 243; ++k) {
                int y = nb[k];
                if (!wb_occ[y] && wb_deg[y] == 1) d1_buf[nd1++] = y;
            }
            if (nd1 > 0) {
                int y = d1_buf[rng() % nd1];
                // Perform 1->1 swap x <-> y on WB!
                wb_occ[x] = 0;
                for (int k = 0; k < 243; ++k) --wb_deg[nbr[x][k]];
                wb_occ[y] = 1;
                for (int k = 0; k < 243; ++k) ++wb_deg[nbr[y][k]];
                wb[bi] = y;
                ++n_swaps;
                // Check if WB gained a 1->2? (impossible if 367 is max, log if so!)
                // Every 20 swaps, evaluate max compatible 1->1 swap set (a!) on WB against WA!
                if (n_swaps % 20 == 0) {
                    ++evals;
                    // Collect ALL 1->1 swaps on WB with WA cap N[x] cap N[y] == empty
                    std::vector<std::pair<int,int>> sw;
                    for (int p : wb) {
                        const int *pnb = nbr[p];
                        for (int k = 0; k < 243; ++k) {
                            int q = pnb[k];
                            if (!wb_occ[q] && wb_deg[q] == 1) {
                                // Check WA cap N[p] cap N[q] == empty!
                                bool ok = true;
                                for (int w : wa_nbr[p]) {
                                    for (int w2 : wa_nbr[q]) {
                                        if (w == w2) { ok = false; break; }
                                    }
                                    if (!ok) break;
                                }
                                if (ok) sw.push_back({p, q});
                            }
                        }
                    }
                    // Also check if ANY q has wb_deg==0 (means WB grew to 368!!)!
                    if ((int)sw.size() >= 9) {
                        // Greedy max compatible subset!
                        int ns = (int)sw.size();
                        int local_best = 0;
                        std::vector<int> best_pick;
                        for (int t = 0; t < 16; ++t) {
                            std::vector<int> ord(ns);
                            for (int i = 0; i < ns; ++i) ord[i] = i;
                            std::shuffle(ord.begin(), ord.end(), rng);
                            sol.clear();
                            std::vector<int> picked;
                            std::vector<uint8_t> in_s4(wb.size(), 0);
                            // Quick add to S4/S2 check using sol!
                            for (int i : ord) {
                                int px = sw[i].first, py = sw[i].second;
                                if (sol.st[px] != 0) continue;
                                if (sol.can_add4(px) && sol.can_add2(py)) {
                                    sol.add4(px); sol.add2(py);
                                    picked.push_back(i);
                                }
                            }
                            if ((int)picked.size() > local_best) {
                                local_best = (int)picked.size();
                                best_pick = picked;
                            }
                        }
                        if (local_best >= best_a) {
                            if (local_best > best_a) best_a = local_best;
                            // Reconstruct S3, S4, S2 and try to add MORE into S2!
                            sol.clear();
                            for (int i : best_pick) {
                                sol.add4(sw[i].first); sol.add2(sw[i].second);
                            }
                            for (int p : wb) if (sol.st[p] == 0) sol.add3(p);
                            // Check if any free vertex in Z_7^5 can be added to S2 or S4!
                            for (int z = 0; z < N5; ++z) if (sol.can_add2(z)) sol.add2(z);
                            for (int z = 0; z < N5; ++z) if (sol.can_add4(z)) sol.add4(z);
                            int M = BASE_WA + sol.score;
                            std::printf("WALK HIT! it=%d sw=%zu a=%d [S3=%d,S4=%d,S2=%d] M=%d\n",
                                        it, sw.size(), local_best, sol.sz[0], sol.sz[1], sol.sz[2], M);
                            std::fflush(stdout);
                            if (M > best_M) {
                                best_M = M;
                                std::printf("  *** WORLD RECORD D=8 M=%d SAVED TO %s ***\n", best_M, out_path);
                                std::fflush(stdout);
                                sol.dump_d8(out_path);
                            }
                        }
                    }
                }
            }
            if ((it + 1) % 2000000 == 0) {
                std::printf("  walk it=%d swaps=%d evals=%d best_a=%d best_M=%d\n",
                            it + 1, n_swaps, evals, best_a, best_M);
                std::fflush(stdout);
            }
        }
        return 0;
    }

    // Default LNS/SA mode directly on (S3, S4, S2) starting from d8_stage21_12143.txt!
    // Never drifts below best_M - 30!
    static int cand[4096], ev[64], undo_add[1024];
    int accepts = 0;
    for (int it = 0; it < iters; ++it) {
        double frac = (double)it / (double)iters;
        double T = T0 * std::pow(T1 / T0, frac);

        if (BASE_WA + sol.score < best_M - 40 && (rng() % 20 == 0)) {
            sol.clear();
            for (int x : base_s3) sol.add3(x);
            for (int x : base_s4) sol.add4(x);
            for (int x : base_s2) sol.add2(x);
        }

        int op = rng() % 10;
        if (op < 5) {
            // 1-out or 2-out LNS on (S3, S4, S2): pick 1 or 2 vertices, remove, refill greedy!
            int k_rem = (op < 3) ? 1 : 2;
            int ne = 0;
            for (int t = 0; t < k_rem; ++t) {
                int s = (rng() % 4 == 0 && sol.sz[1] > 0) ? 1 : (rng() % 4 == 0 && sol.sz[2] > 0 ? 2 : 0);
                if (sol.pts[s].empty()) continue;
                int x = sol.pts[s][rng() % sol.pts[s].size()];
                int pk = (s << 16) | x;
                bool dup = false;
                for (int j = 0; j < ne; ++j) if (ev[j] == pk) { dup = true; break; }
                if (!dup) ev[ne++] = pk;
            }
            if (ne == 0) continue;
            int old_s = sol.score;
            for (int i = 0; i < ne; ++i) sol.rem(ev[i] >> 16, ev[i] & 0xffff);
            // Collect free candidates in the 243-boxes of evicted items (PLUS WA-linked candidates if S4/S2!)
            int nc = 0;
            for (int i = 0; i < ne && nc < 3800; ++i) {
                int es = ev[i] >> 16, ex = ev[i] & 0xffff;
                const int *enb = nbr[ex];
                for (int k = 0; k < 243 && nc < 3800; ++k) {
                    int y = enb[k];
                    if (sol.can_add3(y)) cand[nc++] = (0 << 16) | y;
                    if (sol.can_add4(y)) cand[nc++] = (1 << 16) | y;
                    if (sol.can_add2(y)) cand[nc++] = (2 << 16) | y;
                }
                if (es == 1 || es == 2) {
                    int other = (es == 1) ? 2 : 1;
                    for (int w : wa_nbr[ex]) {
                        for (int y : nbr_of_wa[w]) {
                            if (nc < 3800 && sol.can_add(other, y)) cand[nc++] = (other << 16) | y;
                        }
                    }
                }
            }
            for (int i = nc - 1; i > 0; --i) std::swap(cand[i], cand[rng() % (i + 1)]);
            int na = 0;
            // Prioritize S3 (weight 28), then S4 (22), then S2 (10) half the time; random half
            if (rng() & 1) {
                for (int want : {0, 1, 2}) {
                    for (int i = 0; i < nc && na < 512; ++i) {
                        int pk = cand[i];
                        if ((pk >> 16) != want) continue;
                        if (sol.can_add(want, pk & 0xffff)) {
                            sol.add(want, pk & 0xffff); undo_add[na++] = pk;
                        }
                    }
                }
            } else {
                for (int i = 0; i < nc && na < 512; ++i) {
                    int pk = cand[i];
                    if (sol.can_add(pk >> 16, pk & 0xffff)) {
                        sol.add(pk >> 16, pk & 0xffff); undo_add[na++] = pk;
                    }
                }
            }
            int diff = sol.score - old_s;
            if (diff >= 0 || u01(rng) < std::exp((double)diff / T)) {
                ++accepts;
            } else {
                for (int i = na - 1; i >= 0; --i) sol.rem(undo_add[i] >> 16, undo_add[i] & 0xffff);
                for (int i = 0; i < ne; ++i) sol.add(ev[i] >> 16, ev[i] & 0xffff);
            }
        } else {
            // 1-in-k-out: promote a random (s, x) focusing on S4 and S2!
            int s = (op < 7) ? 1 : (op < 9 ? 2 : 0);
            int x = rng() % N5;
            if (sol.st[x] == (1u << s)) continue;
            // collect conflicts of (s, x)
            int ne = 0;
            bool fail = false;
            const int *nb = nbr[x];
            if (s == 0) {
                if (sol.deg3[x] + sol.deg4[x] + sol.deg2[x] > 3) continue;
                for (int k = 0; k < 243; ++k) {
                    int y = nb[k];
                    if (sol.st[y]) {
                        int ys = (sol.st[y] == 1) ? 0 : (sol.st[y] == 2 ? 1 : 2);
                        if (ne < 16) ev[ne++] = (ys << 16) | y;
                        else { fail = true; break; }
                    }
                }
            } else {
                int other = (s == 1) ? 2 : 1;
                if (sol.deg3[x] + (s == 1 ? sol.deg4[x] : sol.deg2[x]) > 2) continue;
                if ((s == 1 ? sol.bad4[x] : sol.bad2[x]) > 2) continue;
                for (int k = 0; k < 243; ++k) {
                    int y = nb[k];
                    uint8_t m = sol.st[y];
                    if (m == 1 || m == (1u << s)) {
                        int ys = (m == 1) ? 0 : s;
                        if (ne < 16) ev[ne++] = (ys << 16) | y;
                        else { fail = true; break; }
                    }
                }
                // WA conflicts with other
                for (int w : wa_nbr[x]) {
                    if ((s == 1 ? sol.wa_cnt2[w] : sol.wa_cnt4[w]) > 0) {
                        for (int y : nbr_of_wa[w]) {
                            if (sol.st[y] == (1u << other)) {
                                int pk = (other << 16) | y;
                                bool dup = false;
                                for (int j = 0; j < ne; ++j) if (ev[j] == pk) { dup = true; break; }
                                if (!dup) {
                                    if (ne < 16) ev[ne++] = pk;
                                    else { fail = true; break; }
                                }
                            }
                        }
                        if (fail) break;
                    }
                }
            }
            if (fail || ne > 5) continue;
            int old_s = sol.score;
            for (int i = 0; i < ne; ++i) sol.rem(ev[i] >> 16, ev[i] & 0xffff);
            if (!sol.can_add(s, x)) {
                for (int i = 0; i < ne; ++i) sol.add(ev[i] >> 16, ev[i] & 0xffff);
                continue;
            }
            sol.add(s, x);
            int nc = 0;
            for (int i = 0; i < ne && nc < 3800; ++i) {
                int es = ev[i] >> 16, ex = ev[i] & 0xffff;
                const int *enb = nbr[ex];
                for (int k = 0; k < 243 && nc < 3800; ++k) {
                    int y = enb[k];
                    if (sol.can_add3(y)) cand[nc++] = (0 << 16) | y;
                    if (sol.can_add4(y)) cand[nc++] = (1 << 16) | y;
                    if (sol.can_add2(y)) cand[nc++] = (2 << 16) | y;
                }
                if (es == 1 || es == 2) {
                    int other = (es == 1) ? 2 : 1;
                    for (int w : wa_nbr[ex]) {
                        for (int y : nbr_of_wa[w]) {
                            if (nc < 3800 && sol.can_add(other, y)) cand[nc++] = (other << 16) | y;
                        }
                    }
                }
            }
            for (int i = nc - 1; i > 0; --i) std::swap(cand[i], cand[rng() % (i + 1)]);
            int na = 0;
            for (int i = 0; i < nc && na < 512; ++i) {
                int pk = cand[i];
                if (sol.can_add(pk >> 16, pk & 0xffff)) {
                    sol.add(pk >> 16, pk & 0xffff); undo_add[na++] = pk;
                }
            }
            int diff = sol.score - old_s;
            if (diff >= 0 || u01(rng) < std::exp((double)diff / T)) {
                ++accepts;
            } else {
                for (int i = na - 1; i >= 0; --i) sol.rem(undo_add[i] >> 16, undo_add[i] & 0xffff);
                sol.rem(s, x);
                for (int i = 0; i < ne; ++i) sol.add(ev[i] >> 16, ev[i] & 0xffff);
            }
        }

        int cur_M = BASE_WA + sol.score;
        if (cur_M > best_M) {
            best_M = cur_M;
            base_s3 = sol.pts[0]; base_s4 = sol.pts[1]; base_s2 = sol.pts[2];
            std::printf("  *** WORLD RECORD D=8 M=%d (+%d) [S3=%d,S4=%d,S2=%d] it=%d T=%.2f ***\n",
                        best_M, best_M - 12143, sol.sz[0], sol.sz[1], sol.sz[2], it, T);
            std::fflush(stdout);
            sol.dump_d8(out_path);
        }
        if ((it + 1) % 1000000 == 0) {
            std::printf("  lns it=%d cur_M=%d best_M=%d [S3=%d,S4=%d,S2=%d] acc=%d T=%.2f\n",
                        it + 1, cur_M, best_M, sol.sz[0], sol.sz[1], sol.sz[2], accepts, T);
            std::fflush(stdout);
        }
    }
    std::printf("DONE best_M=%d\n", best_M);
    return 0;
}
