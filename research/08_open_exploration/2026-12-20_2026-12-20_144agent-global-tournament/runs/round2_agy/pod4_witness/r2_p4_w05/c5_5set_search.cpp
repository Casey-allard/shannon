#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// Optimize 5 subsets S_0..S_4 of Z_7^5 such that:
//   - each S_i is an independent set in C_7^5
//   - consecutive pairs (S_i, S_{i+1 mod 5}) have zero C_7^5 conflicts (and are disjoint)
//   - maximize sum_{i=0}^4 n[i] * |S_i|
// Starting directly from d8_stage21_12143.txt's exact 5-set factorization (score 12,143)!

static constexpr int N5 = 16807;
static int pow7[5] = {2401, 343, 49, 7, 1};
static int nbr[N5][243]; // 3^5 closed neighborhood of each vertex in Z_7^5
static int n_w[5] = {5, 5, 10, 28, 22};

// Active catalyst pairs (state, 3D) to dump full C_7^8 witness on any improvement!
struct CatPair { int s, u0, u1, u2; };
static std::vector<CatPair> catalyst;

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
                    int y = ((c[0]+d0+7)%7)*2401 + ((c[1]+d1+7)%7)*343
                          + ((c[2]+d2+7)%7)*49   + ((c[3]+d3+7)%7)*7
                          + ((c[4]+d4+7)%7);
                    nbr[x][k++] = y;
                }
    }
}

struct Sol {
    // occ_mask[x]: bit i set if x in S_i
    uint8_t occ[N5];
    // deg[i][x]: number of (j, y) currently active with y in N[x] and d_C5(i, j) <= 1
    uint8_t deg[5][N5];
    int sz[5];
    int score;
    std::vector<int> pts[5];
    int pos[5][N5];
    std::vector<int> all_pts; // packed (i << 16) | x
    int all_pos[5][N5];

    void clear() {
        std::memset(occ, 0, sizeof(occ));
        std::memset(deg, 0, sizeof(deg));
        for (int i = 0; i < 5; ++i) {
            sz[i] = 0;
            pts[i].clear();
            std::fill(pos[i], pos[i] + N5, -1);
            std::fill(all_pos[i], all_pos[i] + N5, -1);
        }
        all_pts.clear();
        score = 0;
    }

    inline bool can_add(int s, int x) const {
        return deg[s][x] == 0;
    }

    inline void add(int s, int x) {
        occ[x] |= (1u << s);
        pos[s][x] = (int)pts[s].size();
        pts[s].push_back(x);
        all_pos[s][x] = (int)all_pts.size();
        all_pts.push_back((s << 16) | x);
        ++sz[s];
        score += n_w[s];
        int sm = (s + 4) % 5, sp = (s + 1) % 5;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) {
            int y = nb[k];
            ++deg[sm][y];
            ++deg[s][y];
            ++deg[sp][y];
        }
    }

    inline void rem(int s, int x) {
        occ[x] &= ~(1u << s);
        int p = pos[s][x];
        int last = pts[s].back();
        pts[s][p] = last;
        pos[s][last] = p;
        pts[s].pop_back();
        pos[s][x] = -1;

        int ap = all_pos[s][x];
        int alast = all_pts.back();
        all_pts[ap] = alast;
        all_pos[alast >> 16][alast & 0xffff] = ap;
        all_pts.pop_back();
        all_pos[s][x] = -1;

        --sz[s];
        score -= n_w[s];
        int sm = (s + 4) % 5, sp = (s + 1) % 5;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) {
            int y = nb[k];
            --deg[sm][y];
            --deg[s][y];
            --deg[sp][y];
        }
    }

    void dump_d8(const char *path) const {
        FILE *fp = std::fopen(path, "w");
        if (!fp) return;
        std::fprintf(fp, "# score=%d sizes=[%d,%d,%d,%d,%d] weights=[%d,%d,%d,%d,%d]\n",
                     score, sz[0], sz[1], sz[2], sz[3], sz[4],
                     n_w[0], n_w[1], n_w[2], n_w[3], n_w[4]);
        for (const auto &cp : catalyst) {
            for (int x : pts[cp.s]) {
                int t = x, c[5];
                for (int i = 4; i >= 0; --i) { c[i] = t % 7; t /= 7; }
                std::fprintf(fp, "%d %d %d %d %d %d %d %d\n",
                             cp.u0, cp.u1, cp.u2, c[0], c[1], c[2], c[3], c[4]);
            }
        }
        std::fclose(fp);
    }

    int count_free(int s) const {
        int f = 0;
        for (int x = 0; x < N5; ++x) if (deg[s][x] == 0) ++f;
        return f;
    }

    int greedy_refill(std::mt19937_64 &rng, int *cand, int nc) {
        for (int i = nc - 1; i > 0; --i) std::swap(cand[i], cand[rng() % (i + 1)]);
        int added = 0;
        for (int i = 0; i < nc; ++i) {
            int packed = cand[i];
            int s = packed >> 16, x = packed & 0xffff;
            if (deg[s][x] == 0) {
                add(s, x);
                cand[added++] = packed; // reuse prefix to record added
            }
        }
        return added;
    }
};

static bool load_init(const char *path, Sol &sol) {
    FILE *fp = std::fopen(path, "r");
    if (!fp) return false;
    sol.clear();
    catalyst.clear();
    char line[256];
    int cur_s = -1, cur_cnt = 0;
    while (std::fgets(line, sizeof(line), fp)) {
        if (line[0] == 'S') {
            int idx, sz, cnt;
            if (std::sscanf(line, "SET %d %d %d", &idx, &sz, &cnt) == 3) {
                cur_s = idx;
                n_w[idx] = cnt;
            }
        } else if (line[0] == 'A') {
            cur_s = -2;
            std::sscanf(line, "ACTIVE %d", &cur_cnt);
        } else if (cur_s >= 0) {
            int a, b, c, d, e;
            if (std::sscanf(line, "%d %d %d %d %d", &a, &b, &c, &d, &e) == 5) {
                int x = a*2401 + b*343 + c*49 + d*7 + e;
                if (!sol.can_add(cur_s, x)) {
                    std::fprintf(stderr, "INIT CONFLICT at state %d x=%d\n", cur_s, x);
                    std::fclose(fp);
                    return false;
                }
                sol.add(cur_s, x);
            }
        } else if (cur_s == -2) {
            int s, u0, u1, u2;
            if (std::sscanf(line, "%d %d %d %d", &s, &u0, &u1, &u2) == 4) {
                catalyst.push_back({s, u0, u1, u2});
            }
        }
    }
    std::fclose(fp);
    return true;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: %s init.txt out_best.txt [iters] [seed] [T0] [T1]\n", argv[0]);
        return 1;
    }
    const char *init_path = argv[1];
    const char *out_path = argv[2];
    int max_iters = (argc > 3) ? std::atoi(argv[3]) : 2000000;
    uint64_t seed = (argc > 4) ? std::strtoull(argv[4], nullptr, 10) : 42ULL;
    double T0 = (argc > 5) ? std::atof(argv[5]) : 25.0;
    double T1 = (argc > 6) ? std::atof(argv[6]) : 0.8;

    build_nbr();
    static Sol sol;
    if (!load_init(init_path, sol)) return 1;
    std::printf("Loaded init: score=%d sizes=[%d,%d,%d,%d,%d] weights=[%d,%d,%d,%d,%d] cat=%zu\n",
                sol.score, sol.sz[0], sol.sz[1], sol.sz[2], sol.sz[3], sol.sz[4],
                n_w[0], n_w[1], n_w[2], n_w[3], n_w[4], catalyst.size());
    std::fflush(stdout);

    int best_score = sol.score;
    int init_score = sol.score;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    static int cand[4096];
    static int evict[64];
    static int undo_add[1024];

    // Weight-biased state picker for proposing additions (s, x)
    int w_cum[5];
    w_cum[0] = 1; w_cum[1] = 2; w_cum[2] = 3; w_cum[3] = 4; w_cum[4] = 5;

    int accepts = 0, improves = 0;
    for (int it = 0; it < max_iters; ++it) {
        double frac = (double)it / (double)max_iters;
        double T = T0 * std::pow(T1 / T0, frac);

        int op = rng() % 10;
        if (op < 5) {
            // Propose inserting a random (s, x) not currently active; evict all conflicting (<= 5)
            int s = rng() % 5;
            int x = rng() % N5;
            if (sol.occ[x] & (1u << s)) continue;

            int ne = 0;
            bool abort = false;
            int sm = (s + 4) % 5, sp = (s + 1) % 5;
            int st_list[3] = {sm, s, sp};
            const int *nb = nbr[x];
            // Quick check using deg[s][x]!
            int d = sol.deg[s][x];
            if (d > 4) continue;
            if (d > 0) {
                for (int k = 0; k < 243 && ne < d; ++k) {
                    int y = nb[k];
                    uint8_t om = sol.occ[y];
                    if (om) {
                        for (int t = 0; t < 3; ++t) {
                            int st = st_list[t];
                            if (om & (1u << st)) {
                                evict[ne++] = (st << 16) | y;
                            }
                        }
                    }
                }
            }
            int old_score = sol.score;
            for (int i = 0; i < ne; ++i) sol.rem(evict[i] >> 16, evict[i] & 0xffff);
            sol.add(s, x);

            // Collect newly freed neighbors around evicted items (priority to high-weight states)
            int nc = 0;
            for (int i = 0; i < ne && nc < 3800; ++i) {
                int es = evict[i] >> 16, ex = evict[i] & 0xffff;
                int esm = (es + 4) % 5, esp = (es + 1) % 5;
                const int *enb = nbr[ex];
                // check all 3 states affected by removing (es, ex)
                for (int k = 0; k < 243 && nc < 3800; ++k) {
                    int y = enb[k];
                    if (sol.deg[esm][y] == 0) cand[nc++] = (esm << 16) | y;
                    if (sol.deg[es][y] == 0)  cand[nc++] = (es  << 16) | y;
                    if (sol.deg[esp][y] == 0) cand[nc++] = (esp << 16) | y;
                }
            }
            // Weighted biased refill: sort by weight desc with random jitter? Just 2-pass: big weights first!
            int na = 0;
            if (nc > 0) {
                // shuffle
                for (int i = nc - 1; i > 0; --i) std::swap(cand[i], cand[rng() % (i + 1)]);
                int pass_order[5] = {3, 4, 2, 0, 1};
                if (rng() & 1) { // alternate: random order vs weight-first order
                    for (int i = 0; i < nc && na < 1024; ++i) {
                        int pk = cand[i];
                        int cs = pk >> 16, cx = pk & 0xffff;
                        if (sol.deg[cs][cx] == 0) {
                            sol.add(cs, cx);
                            undo_add[na++] = pk;
                        }
                    }
                } else {
                    // try higher weight states first
                    for (int po = 0; po < 5 && na < 1024; ++po) {
                        int want = pass_order[po];
                        for (int i = 0; i < nc && na < 1024; ++i) {
                            int pk = cand[i];
                            if ((pk >> 16) != want) continue;
                            int cx = pk & 0xffff;
                            if (sol.deg[want][cx] == 0) {
                                sol.add(want, cx);
                                undo_add[na++] = pk;
                            }
                        }
                    }
                }
            }
            int diff = sol.score - old_score;
            if (diff >= 0 || u01(rng) < std::exp((double)diff / T)) {
                ++accepts;
            } else {
                for (int i = na - 1; i >= 0; --i) sol.rem(undo_add[i] >> 16, undo_add[i] & 0xffff);
                sol.rem(s, x);
                for (int i = 0; i < ne; ++i) sol.add(evict[i] >> 16, evict[i] & 0xffff);
            }
            (void)abort;
        } else {
            // Pick 1 or 2 existing vertices (preferring low-weight or random), remove, refill
            int k_rem = (op < 8) ? 1 : 2;
            if ((int)sol.all_pts.size() < k_rem) continue;
            int ne = 0;
            for (int t = 0; t < k_rem; ++t) {
                int idx = rng() % sol.all_pts.size();
                int pk = sol.all_pts[idx];
                bool dup = false;
                for (int j = 0; j < ne; ++j) if (evict[j] == pk) { dup = true; break; }
                if (!dup) evict[ne++] = pk;
            }
            int old_score = sol.score;
            for (int i = 0; i < ne; ++i) sol.rem(evict[i] >> 16, evict[i] & 0xffff);
            int nc = 0;
            for (int i = 0; i < ne && nc < 3800; ++i) {
                int es = evict[i] >> 16, ex = evict[i] & 0xffff;
                int esm = (es + 4) % 5, esp = (es + 1) % 5;
                const int *enb = nbr[ex];
                for (int k = 0; k < 243 && nc < 3800; ++k) {
                    int y = enb[k];
                    if (sol.deg[esm][y] == 0) cand[nc++] = (esm << 16) | y;
                    if (sol.deg[es][y] == 0)  cand[nc++] = (es  << 16) | y;
                    if (sol.deg[esp][y] == 0) cand[nc++] = (esp << 16) | y;
                }
            }
            int na = 0;
            if (nc > 0) {
                for (int i = nc - 1; i > 0; --i) std::swap(cand[i], cand[rng() % (i + 1)]);
                for (int i = 0; i < nc && na < 1024; ++i) {
                    int pk = cand[i];
                    int cs = pk >> 16, cx = pk & 0xffff;
                    if (sol.deg[cs][cx] == 0) {
                        sol.add(cs, cx);
                        undo_add[na++] = pk;
                    }
                }
            }
            int diff = sol.score - old_score;
            if (diff >= 0 || u01(rng) < std::exp((double)diff / T)) {
                ++accepts;
            } else {
                for (int i = na - 1; i >= 0; --i) sol.rem(undo_add[i] >> 16, undo_add[i] & 0xffff);
                for (int i = 0; i < ne; ++i) sol.add(evict[i] >> 16, evict[i] & 0xffff);
            }
        }

        if (sol.score > best_score) {
            best_score = sol.score;
            ++improves;
            std::printf("NEW BEST score=%d (+%d) sizes=[%d,%d,%d,%d,%d] it=%d T=%.2f\n",
                        best_score, best_score - init_score,
                        sol.sz[0], sol.sz[1], sol.sz[2], sol.sz[3], sol.sz[4], it, T);
            std::fflush(stdout);
            sol.dump_d8(out_path);
        }
        if ((it + 1) % 500000 == 0) {
            std::printf("  prog it=%d cur=%d best=%d sizes=[%d,%d,%d,%d,%d] acc=%d T=%.2f\n",
                        it + 1, sol.score, best_score,
                        sol.sz[0], sol.sz[1], sol.sz[2], sol.sz[3], sol.sz[4], accepts, T);
            std::fflush(stdout);
        }
    }
    (void)w_cum;
    std::printf("DONE best=%d improves=%d\n", best_score, improves);
    return 0;
}
