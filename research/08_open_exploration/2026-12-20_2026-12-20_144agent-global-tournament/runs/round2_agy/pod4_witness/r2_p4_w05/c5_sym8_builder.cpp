#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// Given a 3-D C5-catalyst weight vector n_w = (n0, n1, n2, n3, n4) (e.g. [17,12,11,16,16]),
// find 5 subsets S_0..S_4 of Z_7^5 satisfying the C5 product constraint
//   d_C5(i,j) <= 1 => no C_7^5 conflict (and disjoint for i != j)
// maximizing sum_i n_w[i] * |S_i|!
// Supports:
//   - starting from S_0 = W, S_3 = W (score 367*(n0+n3)) for a single W_367
//   - starting from S_0 = WA, S_3 = WB
//   - random perturbation / SA / LNS with exact catalyst lifting output!

static constexpr int N5 = 16807;
static int nbr[N5][243];
static int n_w[5];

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
                    nbr[x][k++] = ((c[0]+d0+7)%7)*2401 + ((c[1]+d1+7)%7)*343
                                + ((c[2]+d2+7)%7)*49   + ((c[3]+d3+7)%7)*7
                                + ((c[4]+d4+7)%7);
                }
    }
}

struct Sol {
    uint8_t occ[N5];
    uint8_t deg[5][N5];
    int sz[5], score;
    std::vector<int> pts[5];
    int pos[5][N5];
    std::vector<int> all_pts;
    int all_pos[5][N5];

    void clear() {
        std::memset(occ, 0, sizeof(occ));
        std::memset(deg, 0, sizeof(deg));
        for (int i = 0; i < 5; ++i) {
            sz[i] = 0; pts[i].clear();
            std::fill(pos[i], pos[i] + N5, -1);
            std::fill(all_pos[i], all_pos[i] + N5, -1);
        }
        all_pts.clear(); score = 0;
    }
    inline void add(int s, int x) {
        occ[x] |= (1u << s);
        pos[s][x] = (int)pts[s].size();
        pts[s].push_back(x);
        all_pos[s][x] = (int)all_pts.size();
        all_pts.push_back((s << 16) | x);
        ++sz[s]; score += n_w[s];
        int sm = (s + 4) % 5, sp = (s + 1) % 5;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) {
            int y = nb[k];
            ++deg[sm][y]; ++deg[s][y]; ++deg[sp][y];
        }
    }
    inline void rem(int s, int x) {
        occ[x] &= ~(1u << s);
        int p = pos[s][x]; int last = pts[s].back();
        pts[s][p] = last; pos[s][last] = p; pts[s].pop_back(); pos[s][x] = -1;
        int ap = all_pos[s][x]; int alast = all_pts.back();
        all_pts[ap] = alast; all_pos[alast >> 16][alast & 0xffff] = ap;
        all_pts.pop_back(); all_pos[s][x] = -1;
        --sz[s]; score -= n_w[s];
        int sm = (s + 4) % 5, sp = (s + 1) % 5;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) {
            int y = nb[k];
            --deg[sm][y]; --deg[s][y]; --deg[sp][y];
        }
    }
    void dump_5set(const char *path) const {
        FILE *fp = std::fopen(path, "w");
        if (!fp) return;
        std::fprintf(fp, "# score=%d sizes=[%d,%d,%d,%d,%d] weights=[%d,%d,%d,%d,%d]\n",
                     score, sz[0], sz[1], sz[2], sz[3], sz[4],
                     n_w[0], n_w[1], n_w[2], n_w[3], n_w[4]);
        for (int s = 0; s < 5; ++s) {
            std::fprintf(fp, "SET %d %d %d\n", s, sz[s], n_w[s]);
            for (int x : pts[s]) {
                int t = x, c[5];
                for (int i = 4; i >= 0; --i) { c[i] = t % 7; t /= 7; }
                std::fprintf(fp, "%d %d %d %d %d\n", c[0], c[1], c[2], c[3], c[4]);
            }
        }
        std::fclose(fp);
    }
    void dump_d8(const char *path) const {
        if (catalyst.empty()) { dump_5set(path); return; }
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
};

static bool load_cat_and_w(const char *cat_path) {
    FILE *fp = std::fopen(cat_path, "r");
    if (!fp) return false;
    catalyst.clear();
    std::fill(n_w, n_w + 5, 0);
    char line[256];
    while (std::fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        int s, u0, u1, u2;
        if (std::sscanf(line, "%d %d %d %d", &s, &u0, &u1, &u2) == 4) {
            catalyst.push_back({s, u0, u1, u2});
            ++n_w[s];
        }
    }
    std::fclose(fp);
    return !catalyst.empty();
}

static bool load_5d_set(const char *path, std::vector<int> &out) {
    FILE *fp = std::fopen(path, "r");
    if (!fp) return false;
    out.clear();
    char line[256];
    while (std::fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        int a, b, c, d, e;
        if (std::sscanf(line, "%d %d %d %d %d", &a, &b, &c, &d, &e) == 5) {
            out.push_back(a*2401 + b*343 + c*49 + d*7 + e);
        }
    }
    std::fclose(fp);
    return !out.empty();
}

int main(int argc, char **argv) {
    // usage: ./c5_sym8_builder cat.txt W0.txt W3.txt out_d8.txt [iters] [seed] [T0] [T1] [report_min] [init_drop_k]
    if (argc < 5) {
        std::fprintf(stderr, "usage: %s cat.txt W0.txt W3.txt out_d8.txt [iters] [seed] [T0] [T1] [report_min] [drop_k]\n", argv[0]);
        return 1;
    }
    build_nbr();
    if (!load_cat_and_w(argv[1])) { std::fprintf(stderr, "bad cat\n"); return 1; }
    std::vector<int> W0, W3;
    if (!load_5d_set(argv[2], W0) || !load_5d_set(argv[3], W3)) { std::fprintf(stderr, "bad W\n"); return 1; }
    const char *out_path = argv[4];
    int iters = (argc > 5) ? std::atoi(argv[5]) : 4000000;
    uint64_t seed = (argc > 6) ? std::strtoull(argv[6], nullptr, 10) : 42ULL;
    double T0 = (argc > 7) ? std::atof(argv[7]) : 60.0;
    double T1 = (argc > 8) ? std::atof(argv[8]) : 0.8;
    int report_min = (argc > 9) ? std::atoi(argv[9]) : 12144;
    int drop_k = (argc > 10) ? std::atoi(argv[10]) : 0;

    static Sol sol;
    sol.clear();
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Initialize S_0 = W0, S_3 = W3 (optionally dropping drop_k random points from each)
    if (drop_k > 0) {
        std::shuffle(W0.begin(), W0.end(), rng);
        std::shuffle(W3.begin(), W3.end(), rng);
        if ((int)W0.size() > drop_k) W0.resize(W0.size() - drop_k);
        if ((int)W3.size() > drop_k) W3.resize(W3.size() - drop_k);
    }
    for (int x : W0) sol.add(0, x);
    for (int x : W3) sol.add(3, x);
    // Greedily fill S_1, S_2, S_4 with any free vertices
    for (int s : {4, 1, 2}) {
        for (int x = 0; x < N5; ++x) if (sol.deg[s][x] == 0) sol.add(s, x);
    }

    int best_score = sol.score;
    std::printf("Init: score=%d sizes=[%d,%d,%d,%d,%d] weights=[%d,%d,%d,%d,%d] drop_k=%d\n",
                sol.score, sol.sz[0], sol.sz[1], sol.sz[2], sol.sz[3], sol.sz[4],
                n_w[0], n_w[1], n_w[2], n_w[3], n_w[4], drop_k);
    std::fflush(stdout);
    if (best_score >= report_min) sol.dump_d8(out_path);

    static int cand[4096], evict[64], undo_add[1024];
    int pass_order[5] = {0, 3, 4, 1, 2};
    // Sort pass_order by weight descending
    std::sort(pass_order, pass_order + 5, [](int a, int b) { return n_w[a] > n_w[b]; });

    for (int it = 0; it < iters; ++it) {
        double frac = (double)it / (double)iters;
        double T = T0 * std::pow(T1 / T0, frac);

        // 70% propose inserting (s, x) focusing on the small states (1, 2, 4) half the time!
        int op = rng() % 10;
        if (op < 7) {
            int s;
            if (op < 4) {
                // pick among small states (or states with smaller current size)
                int smalls[3] = {1, 2, 4};
                s = smalls[rng() % 3];
            } else {
                s = rng() % 5;
            }
            int x = rng() % N5;
            if (sol.occ[x] & (1u << s)) continue;
            int d = sol.deg[s][x];
            if (d > 4) continue;
            int ne = 0;
            int sm = (s + 4) % 5, sp = (s + 1) % 5;
            int st_list[3] = {sm, s, sp};
            if (d > 0) {
                const int *nb = nbr[x];
                for (int k = 0; k < 243 && ne < d; ++k) {
                    int y = nb[k];
                    uint8_t om = sol.occ[y];
                    if (om) {
                        for (int t = 0; t < 3; ++t) {
                            int st = st_list[t];
                            if (om & (1u << st)) evict[ne++] = (st << 16) | y;
                        }
                    }
                }
            }
            int old_score = sol.score;
            for (int i = 0; i < ne; ++i) sol.rem(evict[i] >> 16, evict[i] & 0xffff);
            sol.add(s, x);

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
                if (rng() & 1) {
                    for (int i = 0; i < nc && na < 1024; ++i) {
                        int pk = cand[i];
                        if (sol.deg[pk >> 16][pk & 0xffff] == 0) {
                            sol.add(pk >> 16, pk & 0xffff);
                            undo_add[na++] = pk;
                        }
                    }
                } else {
                    for (int po = 0; po < 5 && na < 1024; ++po) {
                        int want = pass_order[po];
                        for (int i = 0; i < nc && na < 1024; ++i) {
                            int pk = cand[i];
                            if ((pk >> 16) != want) continue;
                            if (sol.deg[want][pk & 0xffff] == 0) {
                                sol.add(want, pk & 0xffff);
                                undo_add[na++] = pk;
                            }
                        }
                    }
                }
            }
            int diff = sol.score - old_score;
            if (diff >= 0 || u01(rng) < std::exp((double)diff / T)) {
            } else {
                for (int i = na - 1; i >= 0; --i) sol.rem(undo_add[i] >> 16, undo_add[i] & 0xffff);
                sol.rem(s, x);
                for (int i = 0; i < ne; ++i) sol.add(evict[i] >> 16, evict[i] & 0xffff);
            }
        } else {
            int k_rem = (op < 9) ? 1 : 2;
            if ((int)sol.all_pts.size() < k_rem) continue;
            int ne = 0;
            for (int t = 0; t < k_rem; ++t) {
                int pk = sol.all_pts[rng() % sol.all_pts.size()];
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
                    if (sol.deg[pk >> 16][pk & 0xffff] == 0) {
                        sol.add(pk >> 16, pk & 0xffff);
                        undo_add[na++] = pk;
                    }
                }
            }
            int diff = sol.score - old_score;
            if (diff >= 0 || u01(rng) < std::exp((double)diff / T)) {
            } else {
                for (int i = na - 1; i >= 0; --i) sol.rem(undo_add[i] >> 16, undo_add[i] & 0xffff);
                for (int i = 0; i < ne; ++i) sol.add(evict[i] >> 16, evict[i] & 0xffff);
            }
        }
        if (sol.score > best_score) {
            best_score = sol.score;
            if (best_score >= 12100) {
                std::printf("BEST score=%d sizes=[%d,%d,%d,%d,%d] it=%d T=%.2f\n",
                            best_score, sol.sz[0], sol.sz[1], sol.sz[2], sol.sz[3], sol.sz[4], it, T);
                std::fflush(stdout);
            }
            if (best_score >= report_min) {
                std::printf("  *** WORLD RECORD D=8 M=%d SAVED TO %s ***\n", best_score, out_path);
                std::fflush(stdout);
                sol.dump_d8(out_path);
            }
        }
        if ((it + 1) % 1000000 == 0) {
            std::printf("  prog it=%d cur=%d best=%d sizes=[%d,%d,%d,%d,%d] T=%.2f\n",
                        it + 1, sol.score, best_score,
                        sol.sz[0], sol.sz[1], sol.sz[2], sol.sz[3], sol.sz[4], T);
            std::fflush(stdout);
        }
    }
    std::printf("DONE best=%d\n", best_score);
    return 0;
}
