#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

// Co-evolve (WA, WB) — two 367-point independent sets in C_7^5 — via 1->1 plateau swaps!
// Goal: maximize a = |S4| = |S2| where S4 subset WB, S2 subset Z_7^5 \ N[WB \ S4] is an IS,
// and WA cap N[S4] cap N[S2] == empty!
// Any a >= 9 immediately yields a NEW d=8 WORLD RECORD M = 12,111 + 4*a >= 12,147
// using the EXACT 70-vertex C_5 x C_7^3 catalyst of d8_stage21_12143.txt (AND [6,6,13,27,18])!
//
// Bonus: ALSO tracks exact weighted score 28*|S3| + 22*|S4| + 10*|S2| + 1835 (allows |S2| > |S4|)!
// Bonus 2: EVEN tests cascade swaps (repeatedly picking good 1->1 swaps on WB \ S3, which
//          automatically discovers deg==2 cascades like S4[0], S4[1], S4[6] in d8_12143!!).

static constexpr int N5 = 16807;
static int nbr[N5][243];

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

static bool load_pts5(const char *path, std::vector<int> &out) {
    FILE *fp = std::fopen(path, "r");
    if (!fp) return false;
    out.clear();
    char line[256];
    while (std::fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        int a, b, c, d, e;
        if (std::sscanf(line, "%d %d %d %d %d", &a, &b, &c, &d, &e) == 5)
            out.push_back(a*2401 + b*343 + c*49 + d*7 + e);
    }
    std::fclose(fp);
    return !out.empty();
}

static bool load_cat(const char *path) {
    FILE *fp = std::fopen(path, "r");
    if (!fp) return false;
    catalyst.clear();
    char line[256];
    int cur = -1;
    while (std::fgets(line, sizeof(line), fp)) {
        if (line[0] == 'A') { cur = 1; continue; }
        if (cur == 1) {
            int s, u0, u1, u2;
            if (std::sscanf(line, "%d %d %d %d", &s, &u0, &u1, &u2) == 4)
                catalyst.push_back({s, u0, u1, u2});
        }
    }
    std::fclose(fp);
    return !catalyst.empty();
}

struct IS5 {
    std::vector<int> pts;
    uint8_t occ[N5];
    uint8_t deg[N5];
    int pos[N5];

    void init(const std::vector<int> &p) {
        std::memset(occ, 0, sizeof(occ));
        std::memset(deg, 0, sizeof(deg));
        std::fill(pos, pos + N5, -1);
        pts.clear();
        for (int x : p) add(x);
    }
    inline void add(int x) {
        occ[x] = 1; pos[x] = (int)pts.size(); pts.push_back(x);
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) ++deg[nb[k]];
    }
    inline void rem(int x) {
        occ[x] = 0; int p = pos[x], last = pts.back();
        pts[p] = last; pos[last] = p; pts.pop_back(); pos[x] = -1;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) --deg[nb[k]];
    }
    inline void swap_xy(int x, int y) {
        int p = pos[x];
        occ[x] = 0;
        const int *nbx = nbr[x];
        for (int k = 0; k < 243; ++k) --deg[nbx[k]];
        occ[y] = 1;
        pos[y] = p; pos[x] = -1;
        pts[p] = y;
        const int *nby = nbr[y];
        for (int k = 0; k < 243; ++k) ++deg[nby[k]];
    }
};

static inline bool shares_wa_nbr(int x, int y, const IS5 &WA) {
    // Wait: we want WA cap N[x] cap N[y] == empty!
    // Fast check: scan WA.occ in nbr[x] AND check distance to y? Even faster: precompute deg overlap!
    const int *nb = nbr[x];
    for (int k = 0; k < 243; ++k) {
        int w = nb[k];
        if (!WA.occ[w]) continue;
        // check if L_inf(w, y) <= 1
        int a = w, b = y;
        bool adj = true;
        for (int i = 0; i < 5; ++i) {
            int da = a % 7, db = b % 7; a /= 7; b /= 7;
            int d = da - db; if (d < 0) d = -d;
            if (d > 1 && d < 6) { adj = false; break; }
        }
        if (adj) return true;
    }
    return false;
}

// Compute fast cascade swap score: starting from WB and WA, repeatedly find valid (x -> y)
// 1->1 swaps on remaining S3 where y avoids S2 and WA cap N[S4 U {x}] cap N[S2 U {y}] == empty!
static uint8_t s3_deg[N5], s2_deg[N5], wa_hit4[N5], wa_hit2[N5];
static int eval_cascade(const IS5 &WB, const IS5 &WA, std::mt19937_64 &rng,
                        std::vector<int> *out_S4 = nullptr, std::vector<int> *out_S2 = nullptr,
                        int *out_good1 = nullptr, int *out_all1 = nullptr, int trials = 4) {
    // First collect ALL 1->1 swaps on WB (and how many avoid WA!)
    std::vector<std::pair<int,int>> all_sw;
    int all1 = 0, good1 = 0;
    for (int x : WB.pts) {
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) {
            int y = nb[k];
            if (!WB.occ[y] && WB.deg[y] == 1) {
                ++all1;
                if (!shares_wa_nbr(x, y, WA)) {
                    ++good1;
                    all_sw.push_back({x, y});
                }
            }
        }
    }
    if (out_all1) *out_all1 = all1;
    if (out_good1) *out_good1 = good1;
    if (all_sw.empty()) return 0;

    // Fast upper-ish greedy cascade trials!
    int best_a = 0;
    for (int t = 0; t < trials; ++t) {
        // Track S3 remaining (initialized to WB), S4, S2, wa_has4, wa_has2
        std::memcpy(s3_deg, WB.deg, N5);
        std::memset(s2_deg, 0, N5);
        // Track which WA vertices are hit by S4 / S2
        std::vector<int> w_s4, w_s2;
        uint8_t is_s3[N5];
        std::memcpy(is_s3, WB.occ, N5);
        std::vector<int> cur_s4, cur_s2;
        std::vector<uint8_t> bad2(N5, 0), bad4(N5, 0);

        auto try_swap = [&](int x, int y) -> bool {
            if (!is_s3[x]) return false;
            if (s2_deg[y] > 0) return false;
            if (bad4[x] > 0 || bad2[y] > 0) return false;
            // Check self WA conflict!
            if (shares_wa_nbr(x, y, WA)) return false;
            // Commit!
            is_s3[x] = 0;
            const int *nbx = nbr[x];
            for (int k = 0; k < 243; ++k) --s3_deg[nbx[k]];
            const int *nby = nbr[y];
            for (int k = 0; k < 243; ++k) ++s2_deg[nby[k]];
            for (int k = 0; k < 243; ++k) {
                int w = nbx[k];
                if (WA.occ[w]) {
                    const int *nbw = nbr[w];
                    for (int j = 0; j < 243; ++j) bad2[nbw[j]] = 1;
                }
            }
            for (int k = 0; k < 243; ++k) {
                int w = nby[k];
                if (WA.occ[w]) {
                    const int *nbw = nbr[w];
                    for (int j = 0; j < 243; ++j) bad4[nbw[j]] = 1;
                }
            }
            cur_s4.push_back(x);
            cur_s2.push_back(y);
            return true;
        };

        // Round 1: shuffle good 1->1 swaps and apply!
        std::vector<int> ord(all_sw.size());
        for (size_t i = 0; i < ord.size(); ++i) ord[i] = (int)i;
        std::shuffle(ord.begin(), ord.end(), rng);
        for (int idx : ord) try_swap(all_sw[idx].first, all_sw[idx].second);

        // Cascade rounds: check if ANY remaining x in S3 now has a deg_s3==1 neighbor y that works!
        // (Only run cascade if Round 1 already hit >= 5 or on trial 0, for speed!)
        if ((int)cur_s4.size() >= 4 || t == 0) {
            bool progress = true;
            while (progress) {
                progress = false;
                // Find remaining s3 vertices with a free (s3_deg==1) non-s2-conflicting neighbor
                std::vector<std::pair<int,int>> casc;
                for (int x : WB.pts) {
                    if (!is_s3[x] || bad4[x]) continue;
                    const int *nb = nbr[x];
                    for (int k = 0; k < 243; ++k) {
                        int y = nb[k];
                        if (s3_deg[y] == 1 && !is_s3[y] && s2_deg[y] == 0 && !bad2[y]) {
                            casc.push_back({x, y});
                        }
                    }
                }
                if (casc.empty()) break;
                std::shuffle(casc.begin(), casc.end(), rng);
                for (auto &pr : casc) {
                    if (try_swap(pr.first, pr.second)) progress = true;
                }
            }
        }
        if ((int)cur_s4.size() > best_a) {
            best_a = (int)cur_s4.size();
            if (out_S4) *out_S4 = cur_s4;
            if (out_S2) *out_S2 = cur_s2;
        }
    }
    return best_a;
}

static void dump_d8_from_ab(const char *path, const IS5 &WA, const IS5 &WB,
                            const std::vector<int> &S4, const std::vector<int> &S2) {
    // S3 = WB \ S4, S1 = WA cap N[S4], S0 = WA \ S1
    uint8_t in4[N5]; std::memset(in4, 0, sizeof(in4));
    for (int x : S4) in4[x] = 1;
    std::vector<int> S3;
    for (int x : WB.pts) if (!in4[x]) S3.push_back(x);
    std::vector<int> S0, S1;
    for (int w : WA.pts) {
        bool hit = false;
        const int *nb = nbr[w];
        for (int k = 0; k < 243; ++k) if (in4[nb[k]]) { hit = true; break; }
        if (hit) S1.push_back(w); else S0.push_back(w);
    }
    const std::vector<int> *sets[5] = {&S0, &S1, &S2, &S3, &S4};
    int M = 5 * (int)(S0.size() + S1.size()) + 10 * (int)S2.size() + 28 * (int)S3.size() + 22 * (int)S4.size();
    FILE *fp = std::fopen(path, "w");
    if (!fp) return;
    std::fprintf(fp, "# M=%d a=%zu [S0=%zu,S1=%zu,S2=%zu,S3=%zu,S4=%zu]\n",
                 M, S4.size(), S0.size(), S1.size(), S2.size(), S3.size(), S4.size());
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

int main(int argc, char **argv) {
    // usage: ./co_evolve_ab c5_state_init.txt WA.txt WB.txt out_win.txt [steps] [seed] [mode: both|wb_only|wa_only]
    if (argc < 5) return 1;
    build_nbr();
    if (!load_cat(argv[1])) { std::fprintf(stderr, "bad cat\n"); return 1; }
    std::vector<int> pA, pB;
    if (!load_pts5(argv[2], pA) || !load_pts5(argv[3], pB)) { std::fprintf(stderr, "bad WA/WB\n"); return 1; }
    const char *out_path = argv[4];
    int steps = (argc > 5) ? std::atoi(argv[5]) : 200000;
    uint64_t seed = (argc > 6) ? std::strtoull(argv[6], nullptr, 10) : 42ULL;
    const char *mode = (argc > 7) ? argv[7] : "both";

    static IS5 WA, WB;
    WA.init(pA); WB.init(pB);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    int all1 = 0, good1 = 0;
    std::vector<int> bS4, bS2;
    int cur_a = eval_cascade(WB, WA, rng, &bS4, &bS2, &good1, &all1, 16);
    int cur_obj = 100 * cur_a + 10 * good1 + all1;
    int best_a = cur_a, best_g1 = good1, best_obj = cur_obj;
    std::printf("Init (%s): |WA|=%zu |WB|=%zu all1=%d good1=%d a=%d (M=%d)\n",
                mode, WA.pts.size(), WB.pts.size(), all1, good1, cur_a, 12111 + 4 * cur_a);
    std::fflush(stdout);

    int move_wa = (std::strcmp(mode, "wa_only") == 0) ? 1 : (std::strcmp(mode, "both") == 0 ? 2 : 0);
    // Keep track of best (all1, good1) swap-rich WB!
    int sw_count = 0;
    for (int it = 0; it < steps; ++it) {
        double frac = (double)it / (double)steps;
        double T = 18.0 * std::pow(1.0 / 18.0, frac);

        bool do_a = (move_wa == 1) || (move_wa == 2 && (rng() & 1));
        IS5 &target = do_a ? WA : WB;

        // Collect a random 1->1 swap on target!
        int pick_idx = rng() % target.pts.size();
        int x = target.pts[pick_idx];
        int cand[64], nc = 0;
        const int *nb = nbr[x];
        for (int k = 0; k < 243; ++k) {
            int y = nb[k];
            if (!target.occ[y] && target.deg[y] == 1 && nc < 64) cand[nc++] = y;
        }
        if (nc == 0) continue;
        int y = cand[rng() % nc];
        target.swap_xy(x, y);
        ++sw_count;

        // Evaluate (fast: 2 trials, and if good1 rises or cur_a >= 7 run 20 trials!)
        int n_all1 = 0, n_good1 = 0;
        std::vector<int> s4, s2;
        int n_a = eval_cascade(WB, WA, rng, &s4, &s2, &n_good1, &n_all1, 2);
        if (n_a >= best_a - 1 || n_good1 >= best_g1) {
            int n_a2 = eval_cascade(WB, WA, rng, &s4, &s2, &n_good1, &n_all1, 20);
            if (n_a2 > n_a) n_a = n_a2;
        }
        int n_obj = 100 * n_a + 10 * n_good1 + n_all1;
        int diff = n_obj - cur_obj;
        if (diff >= 0 || u01(rng) < std::exp((double)diff / T)) {
            cur_a = n_a; cur_obj = n_obj;
            if (n_good1 > best_g1) best_g1 = n_good1;
            if (n_obj > best_obj) best_obj = n_obj;
            if (n_a > best_a) {
                best_a = n_a;
                std::printf("NEW BEST a=%d => M=%d (+%d) [all1=%d, good1=%d] it=%d sw=%d\n",
                            best_a, 12111 + 4 * best_a, 4 * best_a - 32, n_all1, n_good1, it, sw_count);
                std::fflush(stdout);
                if (best_a >= 9) {
                    std::printf("  *** WORLD RECORD D=8 M=%d SAVED TO %s ***\n", 12111 + 4 * best_a, out_path);
                    std::fflush(stdout);
                    dump_d8_from_ab(out_path, WA, WB, s4, s2);
                }
            }
        } else {
            // undo swap (note: x moved to y at same index pick_idx)
            target.swap_xy(y, x);
        }
        if ((it + 1) % 25000 == 0) {
            std::printf("  prog it=%d sw=%d cur_a=%d best_a=%d best_g1=%d best_M=%d T=%.2f\n",
                        it + 1, sw_count, cur_a, best_a, best_g1, 12111 + 4 * best_a, T);
            std::fflush(stdout);
        }
    }
    std::printf("DONE best_a=%d best_M=%d best_g1=%d\n", best_a, 12111 + 4 * best_a, best_g1);
    return 0;
}
