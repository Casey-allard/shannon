#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <unordered_map>
#include <vector>

static constexpr int N8 = 5764801; // 7^8
static constexpr int D = 8;
static const int POW7[8] = {823543, 117649, 16807, 2401, 343, 49, 7, 1};

static uint8_t occ[N8];
static uint8_t deg[N8];
static int nb_tab[8][7][3]; // nb_tab[ax][c][d+1] = ((c+d+7)%7) * POW7[ax]

static void init_tables() {
    for (int ax = 0; ax < D; ++ax)
        for (int c = 0; c < 7; ++c)
            for (int d = -1; d <= 1; ++d)
                nb_tab[ax][c][d + 1] = ((c + d + 7) % 7) * POW7[ax];
}

static inline void unpack8(int idx, int c[8]) {
    for (int i = 7; i >= 0; --i) { c[i] = idx % 7; idx /= 7; }
}
static inline int pack8(const int c[8]) {
    int r = 0;
    for (int i = 0; i < 8; ++i) r = r * 7 + c[i];
    return r;
}

static inline void fill_box(int idx, int out[6561]) {
    int c[8];
    unpack8(idx, c);
    int b[8][3];
    for (int ax = 0; ax < 8; ++ax) {
        b[ax][0] = nb_tab[ax][c[ax]][0];
        b[ax][1] = nb_tab[ax][c[ax]][1];
        b[ax][2] = nb_tab[ax][c[ax]][2];
    }
    int k = 0;
    for (int i0 = 0; i0 < 3; ++i0) { int s0 = b[0][i0];
     for (int i1 = 0; i1 < 3; ++i1) { int s1 = s0 + b[1][i1];
      for (int i2 = 0; i2 < 3; ++i2) { int s2 = s1 + b[2][i2];
       for (int i3 = 0; i3 < 3; ++i3) { int s3 = s2 + b[3][i3];
        for (int i4 = 0; i4 < 3; ++i4) { int s4 = s3 + b[4][i4];
         for (int i5 = 0; i5 < 3; ++i5) { int s5 = s4 + b[5][i5];
          for (int i6 = 0; i6 < 3; ++i6) { int s6 = s5 + b[6][i6];
           out[k++] = s6 + b[7][0];
           out[k++] = s6 + b[7][1];
           out[k++] = s6 + b[7][2];
          }
         }
        }
       }
      }
     }
    }
}

static inline void update_deg(int idx, int delta) {
    int c[8];
    unpack8(idx, c);
    int b[8][3];
    for (int ax = 0; ax < 8; ++ax) {
        b[ax][0] = nb_tab[ax][c[ax]][0];
        b[ax][1] = nb_tab[ax][c[ax]][1];
        b[ax][2] = nb_tab[ax][c[ax]][2];
    }
    for (int i0 = 0; i0 < 3; ++i0) { int s0 = b[0][i0];
     for (int i1 = 0; i1 < 3; ++i1) { int s1 = s0 + b[1][i1];
      for (int i2 = 0; i2 < 3; ++i2) { int s2 = s1 + b[2][i2];
       for (int i3 = 0; i3 < 3; ++i3) { int s3 = s2 + b[3][i3];
        for (int i4 = 0; i4 < 3; ++i4) { int s4 = s3 + b[4][i4];
         for (int i5 = 0; i5 < 3; ++i5) { int s5 = s4 + b[5][i5];
          for (int i6 = 0; i6 < 3; ++i6) { int s6 = s5 + b[6][i6];
           deg[s6 + b[7][0]] += delta;
           deg[s6 + b[7][1]] += delta;
           deg[s6 + b[7][2]] += delta;
          }
         }
        }
       }
      }
     }
    }
}

static inline bool adj8_idx(int a, int b) {
    for (int i = 0; i < 8; ++i) {
        int da = a % 7, db = b % 7;
        a /= 7; b /= 7;
        int d = da - db;
        if (d < 0) d = -d;
        if (d > 1 && d < 6) return false;
    }
    return true;
}

static std::vector<int> pts;
static int pos_in_pts[N8];

static inline void add_pt(int x) {
    occ[x] = 1;
    pos_in_pts[x] = (int)pts.size();
    pts.push_back(x);
    update_deg(x, +1);
}

static inline void rem_pt(int x) {
    occ[x] = 0;
    int p = pos_in_pts[x];
    int last = pts.back();
    pts[p] = last;
    pos_in_pts[last] = p;
    pts.pop_back();
    pos_in_pts[x] = -1;
    update_deg(x, -1);
}

static void save_pts(const char *path) {
    FILE *fp = std::fopen(path, "w");
    if (!fp) return;
    std::fprintf(fp, "# M=%zu exact C7^8 independent set\n", pts.size());
    int c[8];
    for (int x : pts) {
        unpack8(x, c);
        std::fprintf(fp, "%d %d %d %d %d %d %d %d\n", c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]);
    }
    std::fclose(fp);
}

static bool load_pts(const char *path) {
    FILE *fp = std::fopen(path, "r");
    if (!fp) return false;
    std::memset(occ, 0, sizeof(occ));
    std::memset(deg, 0, sizeof(deg));
    std::fill(pos_in_pts, pos_in_pts + N8, -1);
    pts.clear();
    char line[256];
    while (std::fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        int c[8];
        if (std::sscanf(line, "%d %d %d %d %d %d %d %d",
                        &c[0], &c[1], &c[2], &c[3], &c[4], &c[5], &c[6], &c[7]) == 8) {
            int x = pack8(c);
            if (deg[x] != 0) {
                std::fprintf(stderr, "LOAD CONFLICT at x=%d\n", x);
                std::fclose(fp);
                return false;
            }
            add_pt(x);
        }
    }
    std::fclose(fp);
    return true;
}

// Fast exact check: does candidate set cand[0..nc) contain an independent set of size >= target?
// Uses simple bitmask branch-and-bound when nc <= 64.
static bool find_is_exact(const int *cand, int nc, int target, std::vector<int> &out) {
    if (nc < target) return false;
    if (target <= 0) { out.clear(); return true; }
    if (nc > 64) return false;
    uint64_t non_adj[64];
    for (int i = 0; i < nc; ++i) {
        uint64_t m = 0;
        for (int j = i + 1; j < nc; ++j) {
            if (!adj8_idx(cand[i], cand[j])) m |= (1ULL << j);
        }
        non_adj[i] = m;
    }
    std::vector<int> cur;
    auto dfs = [&](auto &&self, uint64_t avail, int need) -> bool {
        if (need == 0) { out = cur; return true; }
        if (__builtin_popcountll(avail) < need) return false;
        while (avail) {
            int i = __builtin_ctzll(avail);
            avail &= ~(1ULL << i);
            cur.push_back(cand[i]);
            if (self(self, avail & non_adj[i], need - 1)) return true;
            cur.pop_back();
            if (__builtin_popcountll(avail) < need) return false;
        }
        return false;
    };
    uint64_t all = (nc == 64) ? ~0ULL : ((1ULL << nc) - 1ULL);
    return dfs(dfs, all, target);
}

static int box_buf[6561];
static int free_buf[131072];
static uint32_t seen_stamp[N8];
static uint32_t cur_stamp = 1;

static int collect_free_from_removed(const std::vector<int> &removed, int *out, int max_out) {
    if (++cur_stamp == 0) {
        std::memset(seen_stamp, 0, sizeof(seen_stamp));
        cur_stamp = 1;
    }
    int nf = 0;
    for (int v : removed) {
        fill_box(v, box_buf);
        for (int k = 0; k < 6561; ++k) {
            int u = box_buf[k];
            if (deg[u] == 0 && seen_stamp[u] != cur_stamp) {
                seen_stamp[u] = cur_stamp;
                if (nf < max_out) out[nf++] = u;
            }
        }
    }
    return nf;
}

// Greedy maximal IS refill on free_buf[0..nf), biased toward lower internal degree!
static int refill_greedy(int *cands, int nc, std::vector<int> &added, std::mt19937_64 &rng, bool shuffle_only) {
    added.clear();
    if (nc == 0) return 0;
    for (int i = nc - 1; i > 0; --i) std::swap(cands[i], cands[rng() % (i + 1)]);
    if (shuffle_only || nc > 500) {
        for (int i = 0; i < nc; ++i) {
            int u = cands[i];
            if (deg[u] == 0) {
                add_pt(u);
                added.push_back(u);
            }
        }
    } else {
        // min-degree greedy among remaining free vertices
        static uint8_t alive[600];
        std::memset(alive, 1, nc);
        for (int step = 0; step < nc; ++step) {
            int best = -1, best_d = 1000000;
            for (int i = 0; i < nc; ++i) {
                if (!alive[i]) continue;
                int u = cands[i];
                if (deg[u] != 0) { alive[i] = 0; continue; }
                int d = 0;
                for (int j = 0; j < nc; ++j) {
                    if (alive[j] && j != i && deg[cands[j]] == 0 && adj8_idx(u, cands[j])) ++d;
                }
                if (d < best_d) { best_d = d; best = i; if (d == 0) break; }
            }
            if (best < 0) break;
            alive[best] = 0;
            add_pt(cands[best]);
            added.push_back(cands[best]);
        }
    }
    return (int)added.size();
}

// Exact scan of ALL pairs sharing a deg==2 non-code vertex!
static int scan_all_2to3(const char *out_path) {
    std::printf("Scanning all deg==2 pairs for exact 2->3 swaps...\n");
    std::fflush(stdout);
    // For every pair (i, j) of code points with 0 < d_inf <= 2, check if removing them opens IS >= 3.
    // Even faster: find ALL deg==2 vertices and record their pair of code neighbors!
    std::vector<int> d2_verts;
    d2_verts.reserve(50000);
    for (int x = 0; x < N8; ++x) if (!occ[x] && deg[x] == 2) d2_verts.push_back(x);
    std::printf("  deg==2 non-code vertices: %zu\n", d2_verts.size());

    // Build pair map using box scan on pts?Wait: sum of (idx+1) is not enough for deg==2,
    // use sum1 = sum(id), sum2 = sum(id^2) -> EXACT recovery of both ids from uint64 sums!
    static std::vector<uint32_t> s1(N8, 0);
    static std::vector<uint64_t> s2(N8, 0);
    for (int i = 0; i < (int)pts.size(); ++i) {
        uint64_t id = (uint64_t)i + 1;
        uint64_t id2 = id * id;
        fill_box(pts[i], box_buf);
        for (int k = 0; k < 6561; ++k) {
            int u = box_buf[k];
            if (!occ[u] && deg[u] == 2) {
                s1[u] += (uint32_t)id;
                s2[u] += id2;
            }
        }
    }
    std::vector<uint64_t> pairs;
    pairs.reserve(d2_verts.size());
    for (int u : d2_verts) {
        uint64_t a_plus_b = s1[u];
        uint64_t a2_plus_b2 = s2[u];
        // (a - b)^2 = 2*(a^2+b^2) - (a+b)^2
        uint64_t disc = 2 * a2_plus_b2 - a_plus_b * a_plus_b;
        uint64_t diff = (uint64_t)std::llround(std::sqrt((double)disc));
        while (diff * diff < disc) ++diff;
        while (diff * diff > disc) --diff;
        uint64_t i = (a_plus_b - diff) / 2 - 1;
        uint64_t j = (a_plus_b + diff) / 2 - 1;
        if (i < j && j < pts.size()) {
            pairs.push_back((i << 32) | j);
        }
    }
    std::sort(pairs.begin(), pairs.end());
    pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
    std::printf("  unique code-vertex pairs sharing a deg==2 vertex: %zu\n", pairs.size());
    std::fflush(stdout);

    // Save original indices to coordinates
    std::vector<int> orig_pts = pts;
    int max_nc = 0, big_nc = 0, wins = 0;
    std::vector<int> rem_v(2), added;
    for (size_t pi = 0; pi < pairs.size(); ++pi) {
        int a = orig_pts[pairs[pi] >> 32];
        int b = orig_pts[pairs[pi] & 0xffffffffULL];
        rem_pt(a);
        rem_pt(b);
        rem_v[0] = a; rem_v[1] = b;
        int nc = collect_free_from_removed(rem_v, free_buf, 1024);
        if (nc > max_nc) max_nc = nc;
        if (nc > 64) ++big_nc;
        if (nc >= 3 && nc <= 64) {
            if (find_is_exact(free_buf, nc, 3, added)) {
                ++wins;
                for (int x : added) add_pt(x);
                std::printf("  EXACT 2->3 WIN!! new M=%zu (removed %d, %d; added %zu)\n",
                            pts.size(), a, b, added.size());
                save_pts(out_path);
                return wins;
            }
        }
        add_pt(a);
        add_pt(b);
    }
    std::printf("  2->3 scan complete: wins=%d, max_nc=%d, skipped(nc>64)=%d\n", wins, max_nc, big_nc);
    std::fflush(stdout);
    return wins;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: %s init_d8.txt out_best.txt [mode: 2to3|lns|both] [iters] [seed]\n", argv[0]);
        return 1;
    }
    const char *init_path = argv[1];
    const char *out_path = argv[2];
    const char *mode = (argc > 3) ? argv[3] : "both";
    int iters = (argc > 4) ? std::atoi(argv[4]) : 30000;
    uint64_t seed = (argc > 5) ? std::strtoull(argv[5], nullptr, 10) : 42ULL;

    init_tables();
    if (!load_pts(init_path)) return 1;
    std::printf("Loaded %s: M=%zu (0 conflicts verified)\n", init_path, pts.size());
    std::fflush(stdout);

    if (std::strcmp(mode, "2to3") == 0 || std::strcmp(mode, "both") == 0) {
        if (scan_all_2to3(out_path) > 0) return 0;
    }
    if (std::strcmp(mode, "2to3") == 0) return 0;

    // Pre-index 3D fibers for fiber-release moves!
    std::vector<int> base_pts = pts;
    int base_M = (int)pts.size();
    int best_M = base_M;
    std::mt19937_64 rng(seed);

    // Plateau walk + LNS loop!
    int plateau_moves = 0, big_accepts = 0;
    std::vector<int> rem_v, added;
    for (int outer = 0; outer < iters; ++outer) {
        int cur_M = (int)pts.size();
        // Reset back to base occasionally if drifted down
        if (cur_M < base_M - 3 && (rng() % 5 == 0)) {
            std::memset(occ, 0, sizeof(occ));
            std::memset(deg, 0, sizeof(deg));
            std::fill(pos_in_pts, pos_in_pts + N8, -1);
            pts.clear();
            for (int x : base_pts) add_pt(x);
            cur_M = (int)pts.size();
        }

        int op = rng() % 10;
        if (op < 6) {
            // Fast 1-for-k plateau/improving move!
            int v = pts[rng() % pts.size()];
            rem_pt(v);
            rem_v.assign(1, v);
            int nc = collect_free_from_removed(rem_v, free_buf, 1024);
            refill_greedy(free_buf, nc, added, rng, false);
            int gain = (int)added.size() - 1;
            if (gain > 0) {
                if ((int)pts.size() > best_M) {
                    best_M = (int)pts.size();
                    std::printf("LNS IMPROVE!! M=%d (outer=%d, 1->%zu)\n", best_M, outer, added.size());
                    std::fflush(stdout);
                    save_pts(out_path);
                    base_pts = pts;
                    base_M = best_M;
                }
            } else if (gain == 0) {
                // Keep plateau move (diversifies the code!)
                ++plateau_moves;
            } else {
                for (int x : added) rem_pt(x);
                add_pt(v);
            }
        } else if (op < 9) {
            // Local spatial ball ruin-and-recreate (pick center vertex v, remove k nearby code vertices)
            int k_rem = 2 + (rng() % 7);
            int center = pts[rng() % pts.size()];
            int cc[8]; unpack8(center, cc);
            rem_v.clear();
            rem_v.push_back(center);
            // collect nearby code vertices (L_inf <= 2)
            std::vector<int> near;
            for (int x : pts) {
                if (x == center) continue;
                int c[8]; unpack8(x, c);
                int md = 0;
                for (int ax = 0; ax < 8; ++ax) {
                    int d = std::abs(c[ax] - cc[ax]);
                    d = std::min(d, 7 - d);
                    if (d > md) md = d;
                    if (md > 2) break;
                }
                if (md <= 2) near.push_back(x);
            }
            for (int i = (int)near.size() - 1; i > 0; --i) std::swap(near[i], near[rng() % (i + 1)]);
            for (int i = 0; i < (int)near.size() && (int)rem_v.size() < k_rem; ++i) rem_v.push_back(near[i]);
            int old_sz = (int)pts.size();
            for (int v : rem_v) rem_pt(v);
            int nc = collect_free_from_removed(rem_v, free_buf, 8192);
            // Try up to 4 random greedy refills and keep the best!
            int best_add = -1;
            std::vector<int> best_added;
            for (int t = 0; t < 4; ++t) {
                refill_greedy(free_buf, nc, added, rng, t >= 2);
                if ((int)added.size() > best_add) {
                    best_add = (int)added.size();
                    best_added = added;
                }
                for (int x : added) rem_pt(x);
            }
            for (int x : best_added) add_pt(x);
            int new_sz = (int)pts.size();
            if (new_sz >= old_sz || (new_sz >= base_M - 1 && (rng() % 20 == 0))) {
                if (new_sz >= old_sz) ++big_accepts;
                if (new_sz > best_M) {
                    best_M = new_sz;
                    std::printf("LNS IMPROVE!! M=%d (outer=%d, ball %zu->%d, nc=%d)\n",
                                best_M, outer, rem_v.size(), best_add, nc);
                    std::fflush(stdout);
                    save_pts(out_path);
                    base_pts = pts;
                    base_M = best_M;
                }
            } else {
                for (int x : best_added) rem_pt(x);
                for (int v : rem_v) add_pt(v);
            }
        } else {
            // Fiber release: remove an entire 3D fiber (first 3 coords match a random point)!
            int pick = pts[rng() % pts.size()];
            int pc[8]; unpack8(pick, pc);
            rem_v.clear();
            for (int x : pts) {
                int c[8]; unpack8(x, c);
                if (c[0] == pc[0] && c[1] == pc[1] && c[2] == pc[2]) rem_v.push_back(x);
            }
            if (rem_v.size() > 60) continue; // only small fibers (8 or 26)
            int old_sz = (int)pts.size();
            for (int v : rem_v) rem_pt(v);
            int nc = collect_free_from_removed(rem_v, free_buf, 32768);
            int best_add = -1;
            std::vector<int> best_added;
            for (int t = 0; t < 4; ++t) {
                refill_greedy(free_buf, nc, added, rng, true);
                if ((int)added.size() > best_add) {
                    best_add = (int)added.size();
                    best_added = added;
                }
                for (int x : added) rem_pt(x);
            }
            for (int x : best_added) add_pt(x);
            int new_sz = (int)pts.size();
            if (new_sz >= old_sz) {
                ++big_accepts;
                if (new_sz > best_M) {
                    best_M = new_sz;
                    std::printf("FIBER IMPROVE!! M=%d (outer=%d, fib %zu->%d, nc=%d)\n",
                                best_M, outer, rem_v.size(), best_add, nc);
                    std::fflush(stdout);
                    save_pts(out_path);
                    base_pts = pts;
                    base_M = best_M;
                }
            } else {
                for (int x : best_added) rem_pt(x);
                for (int v : rem_v) add_pt(v);
            }
        }

        if ((outer + 1) % 5000 == 0) {
            std::printf("  prog outer=%d cur=%zu best=%d plateau=%d big_acc=%d\n",
                        outer + 1, pts.size(), best_M, plateau_moves, big_accepts);
            std::fflush(stdout);
        }
    }
    std::printf("LNS DONE best_M=%d plateau=%d big_acc=%d\n", best_M, plateau_moves, big_accepts);
    return 0;
}
