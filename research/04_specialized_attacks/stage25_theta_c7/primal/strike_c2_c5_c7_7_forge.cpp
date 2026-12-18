// Cycle 7 Strike C2: Unquotiented C_5 x C_7^7 Exact-Q(S) + |S| L3-Cache C++ Forge!
// Graph: C_5 ⊠ C_7^7 (5 * 823,543 = 4,117,715 vertices; deg = 6,560).
// Targets (#82 from @cross-field-synth):
//   - World Record Break: Q(S) >= 15,236,411 (3.258840066218353^14 = 15,236,410.335!)
//     * Balanced [1,1,1,1,1]: |S| >= 8,729 (max_adj = 3,492 <= 3,686, +194 headroom!)
//     * Medium   [2,2,3,2,3]: |S| >= 8,700 (max_adj = 3,625 <= 3,686, +61 headroom)
//     * Min-|S|  [1285,1844,1842,1841,1845]: |S| = 8,657, Q = 15,237,812+
//     * DO NOT target [1,1,2,1,2] (requires 3a = 3,705 > 3,686)!
//   - Strict 5-Min Kill Gate (#78 / #81): kill immediately if Q stalls far below 15,236,411!
//
// Memory layout: uint8_t blk[NTOT] (4.12 MB) + uint8_t inS[NTOT] (4.12 MB? Use bitset = 0.51 MB!)
// -> ~4.7 MB hot per worker -> 12 workers = ~56 MB, fits 100% inside Ryzen 9 9950X 64 MB L3 cache!

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static constexpr int N7 = 823543;        // 7^7
static constexpr int NTOT = 5 * N7;      // 4,117,715
static constexpr int POW7[7] = {117649, 16807, 2401, 343, 49, 7, 1};
static constexpr int C5_NB[5][3] = {
    {4, 0, 1}, {0, 1, 2}, {1, 2, 3}, {2, 3, 4}, {3, 4, 0}
};
static int8_t NB1_7[7][3];
static int8_t COORD7[N7][7];

static void init_tables() {
    for (int x = 0; x < 7; ++x) {
        NB1_7[x][0] = (int8_t)((x + 6) % 7);
        NB1_7[x][1] = (int8_t)x;
        NB1_7[x][2] = (int8_t)((x + 1) % 7);
    }
    for (int id = 0; id < N7; ++id) {
        int r = id;
        for (int c = 0; c < 7; ++c) {
            COORD7[id][c] = (int8_t)(r / POW7[c]);
            r %= POW7[c];
        }
    }
}

static inline int64_t exact_Q(const int cnt[5], int& best_u) {
    int64_t best = -1;
    best_u = 0;
    for (int u = 0; u < 5; ++u) {
        int64_t s0 = cnt[u];
        int64_t s14 = cnt[(u + 1) % 5] + cnt[(u + 4) % 5];
        int64_t s23 = cnt[(u + 2) % 5] + cnt[(u + 3) % 5];
        int64_t q = s0 * s0 + s14 * s23;
        if (q > best) { best = q; best_u = u; }
    }
    return best;
}

static inline int64_t Q_after_swap(const int cnt[5], int tu, int tv) {
    int c2[5] = {cnt[0], cnt[1], cnt[2], cnt[3], cnt[4]};
    c2[tu] -= 1;
    c2[tv] += 1;
    int du;
    return exact_Q(c2, du);
}

static inline bool is_adj_c5_c7_7(int v1, int v2) {
    int t1 = v1 / N7, x1 = v1 % N7;
    int t2 = v2 / N7, x2 = v2 % N7;
    int dt = t1 - t2;
    if (dt < 0) dt += 5;
    if (dt != 0 && dt != 1 && dt != 4) return false;
    const int8_t* a = COORD7[x1];
    const int8_t* b = COORD7[x2];
    for (int c = 0; c < 7; ++c) {
        int d = a[c] - b[c];
        if (d < -1 && d > -6) return false;
        if (d > 1 && d < 6) return false;
    }
    return true;
}

// Compact L3-cache-hot worker (~4.7 MB!)
struct Worker {
    std::vector<uint8_t> blk;       // 4.12 MB (max blk in any sparse IS is <= 50 << 255!)
    std::vector<uint64_t> inS_bits; // 0.52 MB bitset!
    std::vector<int32_t> S_list;
    std::vector<int32_t> free_list;
    int cnt[5] = {0, 0, 0, 0, 0};
    // Tiny hash table for penalties (only active/recently touched vertices -> zero 16MB array!)
    std::vector<uint16_t> pen_hash; // 65536 * 2 = 128 KB!

    Worker() : blk(NTOT, 0), inS_bits((NTOT + 63) / 64, 0ULL), pen_hash(65536, 0) {
        S_list.reserve(10000);
        free_list.reserve(8192);
    }

    inline bool inS(int v) const { return (inS_bits[v >> 6] >> (v & 63)) & 1ULL; }
    inline void set_inS(int v) { inS_bits[v >> 6] |= (1ULL << (v & 63)); }
    inline void clr_inS(int v) { inS_bits[v >> 6] &= ~(1ULL << (v & 63)); }
    inline uint16_t get_pen(int v) const { return pen_hash[(uint32_t)(v * 2654435761u) >> 16]; }
    inline void inc_pen(int v) {
        uint32_t h = (uint32_t)(v * 2654435761u) >> 16;
        if (pen_hash[h] < 60000) pen_hash[h] += 1;
    }
    inline void decay_pen() {
        for (size_t i = 0; i < pen_hash.size(); ++i) pen_hash[i] >>= 1;
    }

    void reset() {
        std::fill(blk.begin(), blk.end(), 0);
        std::fill(inS_bits.begin(), inS_bits.end(), 0ULL);
        std::fill(pen_hash.begin(), pen_hash.end(), 0);
        S_list.clear();
        free_list.clear();
        for (int i = 0; i < 5; ++i) cnt[i] = 0;
    }

    // Fast closed-neighborhood delta (+1 or -1) over all 3 * 3^7 = 6,561 closed neighbors (excluding self? No, include self or exclude self!)
    // Convention: blk[u] counts number of neighbors of u in S (EXCLUDING u itself!).
    void add_v(int v) {
        set_inS(v);
        S_list.push_back(v);
        int t = v / N7;
        int x = v % N7;
        cnt[t] += 1;
        const int8_t* co = COORD7[x];
        int c0[3] = {NB1_7[co[0]][0]*POW7[0], NB1_7[co[0]][1]*POW7[0], NB1_7[co[0]][2]*POW7[0]};
        int c1[3] = {NB1_7[co[1]][0]*POW7[1], NB1_7[co[1]][1]*POW7[1], NB1_7[co[1]][2]*POW7[1]};
        int c2[3] = {NB1_7[co[2]][0]*POW7[2], NB1_7[co[2]][1]*POW7[2], NB1_7[co[2]][2]*POW7[2]};
        int c3[3] = {NB1_7[co[3]][0]*POW7[3], NB1_7[co[3]][1]*POW7[3], NB1_7[co[3]][2]*POW7[3]};
        int c4[3] = {NB1_7[co[4]][0]*POW7[4], NB1_7[co[4]][1]*POW7[4], NB1_7[co[4]][2]*POW7[4]};
        int c5[3] = {NB1_7[co[5]][0]*POW7[5], NB1_7[co[5]][1]*POW7[5], NB1_7[co[5]][2]*POW7[5]};
        int c6[3] = {NB1_7[co[6]][0], NB1_7[co[6]][1], NB1_7[co[6]][2]};

        uint8_t* __restrict__ b0 = blk.data() + C5_NB[t][0] * N7;
        uint8_t* __restrict__ b1 = blk.data() + C5_NB[t][1] * N7;
        uint8_t* __restrict__ b2 = blk.data() + C5_NB[t][2] * N7;

        for (int i0 = 0; i0 < 3; ++i0)
          for (int i1 = 0; i1 < 3; ++i1)
            for (int i2 = 0; i2 < 3; ++i2)
              for (int i3 = 0; i3 < 3; ++i3) {
                  int base3 = c0[i0] + c1[i1] + c2[i2] + c3[i3];
                  for (int i4 = 0; i4 < 3; ++i4) {
                      int base4 = base3 + c4[i4];
                      for (int i5 = 0; i5 < 3; ++i5) {
                          int base5 = base4 + c5[i5];
                          int p0 = base5 + c6[0];
                          int p1 = base5 + c6[1];
                          int p2 = base5 + c6[2];
                          b0[p0]++; b0[p1]++; b0[p2]++;
                          b1[p0]++; b1[p1]++; b1[p2]++;
                          b2[p0]++; b2[p1]++; b2[p2]++;
                      }
                  }
              }
        // Subtract self (b1 is slice t!)
        blk[v]--;
    }

    void rem_v_idx(int s_idx) {
        int v = S_list[s_idx];
        S_list[s_idx] = S_list.back();
        S_list.pop_back();
        clr_inS(v);
        int t = v / N7;
        int x = v % N7;
        cnt[t] -= 1;
        const int8_t* co = COORD7[x];
        int c0[3] = {NB1_7[co[0]][0]*POW7[0], NB1_7[co[0]][1]*POW7[0], NB1_7[co[0]][2]*POW7[0]};
        int c1[3] = {NB1_7[co[1]][0]*POW7[1], NB1_7[co[1]][1]*POW7[1], NB1_7[co[1]][2]*POW7[1]};
        int c2[3] = {NB1_7[co[2]][0]*POW7[2], NB1_7[co[2]][1]*POW7[2], NB1_7[co[2]][2]*POW7[2]};
        int c3[3] = {NB1_7[co[3]][0]*POW7[3], NB1_7[co[3]][1]*POW7[3], NB1_7[co[3]][2]*POW7[3]};
        int c4[3] = {NB1_7[co[4]][0]*POW7[4], NB1_7[co[4]][1]*POW7[4], NB1_7[co[4]][2]*POW7[4]};
        int c5[3] = {NB1_7[co[5]][0]*POW7[5], NB1_7[co[5]][1]*POW7[5], NB1_7[co[5]][2]*POW7[5]};
        int c6[3] = {NB1_7[co[6]][0], NB1_7[co[6]][1], NB1_7[co[6]][2]};

        int t0 = C5_NB[t][0], t1 = C5_NB[t][1], t2 = C5_NB[t][2];
        uint8_t* __restrict__ b0 = blk.data() + t0 * N7;
        uint8_t* __restrict__ b1 = blk.data() + t1 * N7;
        uint8_t* __restrict__ b2 = blk.data() + t2 * N7;

        blk[v]++; // compensate self
        for (int i0 = 0; i0 < 3; ++i0)
          for (int i1 = 0; i1 < 3; ++i1)
            for (int i2 = 0; i2 < 3; ++i2)
              for (int i3 = 0; i3 < 3; ++i3) {
                  int base3 = c0[i0] + c1[i1] + c2[i2] + c3[i3];
                  for (int i4 = 0; i4 < 3; ++i4) {
                      int base4 = base3 + c4[i4];
                      for (int i5 = 0; i5 < 3; ++i5) {
                          int base5 = base4 + c5[i5];
                          int p0 = base5 + c6[0];
                          int p1 = base5 + c6[1];
                          int p2 = base5 + c6[2];
                          if (--b0[p0] == 0) free_list.push_back(t0 * N7 + p0);
                          if (--b0[p1] == 0) free_list.push_back(t0 * N7 + p1);
                          if (--b0[p2] == 0) free_list.push_back(t0 * N7 + p2);
                          if (--b1[p0] == 0) free_list.push_back(t1 * N7 + p0);
                          if (--b1[p1] == 0) free_list.push_back(t1 * N7 + p1);
                          if (--b1[p2] == 0) free_list.push_back(t1 * N7 + p2);
                          if (--b2[p0] == 0) free_list.push_back(t2 * N7 + p0);
                          if (--b2[p1] == 0) free_list.push_back(t2 * N7 + p1);
                          if (--b2[p2] == 0) free_list.push_back(t2 * N7 + p2);
                      }
                  }
              }
    }

    // Drain free_list greedily, picking best Q-gain / lowest penalty!
    int drain_free(std::mt19937_64& rng, int mode) {
        int added = 0;
        while (!free_list.empty()) {
            // Compact valid free candidates (blk[v]==0 && !inS(v))
            int best_idx = -1;
            double best_sc = -1e18;
            int lim = std::min((int)free_list.size(), 64);
            // Pop stale from back first
            while (!free_list.empty()) {
                int v = free_list.back();
                if (blk[v] == 0 && !inS(v)) break;
                free_list.pop_back();
            }
            if (free_list.empty()) break;
            if ((int)free_list.size() <= 32) {
                int dummy;
                int64_t q0 = exact_Q(cnt, dummy);
                for (int i = (int)free_list.size() - 1; i >= 0; --i) {
                    int v = free_list[i];
                    if (blk[v] != 0 || inS(v)) {
                        free_list[i] = free_list.back();
                        free_list.pop_back();
                        continue;
                    }
                    int t = v / N7;
                    double sc = 0.0;
                    if (mode == 0) {
                        // Balanced |S| + mild balance preference
                        sc = -0.02 * cnt[t] - 0.1 * get_pen(v) + (rng() & 255) * 1e-4;
                    } else {
                        // Exact Q-gain!
                        int c2[5] = {cnt[0],cnt[1],cnt[2],cnt[3],cnt[4]};
                        c2[t] += 1;
                        int d2;
                        sc = (double)(exact_Q(c2, d2) - q0) - 5.0 * get_pen(v) + (rng() & 255) * 1e-3;
                    }
                    if (sc > best_sc) { best_sc = sc; best_idx = i; }
                }
            } else {
                best_idx = (int)(rng() % free_list.size());
                int v = free_list[best_idx];
                if (blk[v] != 0 || inS(v)) {
                    free_list[best_idx] = free_list.back();
                    free_list.pop_back();
                    continue;
                }
            }
            if (best_idx < 0) break;
            int v = free_list[best_idx];
            free_list[best_idx] = free_list.back();
            free_list.pop_back();
            if (blk[v] == 0 && !inS(v)) {
                add_v(v);
                ++added;
            }
        }
        return added;
    }

    // Full scan to find ALL free vertices (used after seed load or big perturbation)
    int full_free_fill(std::mt19937_64& rng, int mode) {
        free_list.clear();
        for (int v = 0; v < NTOT; ++v) {
            if (blk[v] == 0 && !inS(v)) free_list.push_back(v);
        }
        std::shuffle(free_list.begin(), free_list.end(), rng);
        return drain_free(rng, mode);
    }

    // Collect blk==1 neighbors of u = S_list[s_idx] (scans 6,560 bytes in ~0.8 us!)
    // Immediately executes an exact (2,1)-swap if two non-adjacent blk==1 neighbors exist!
    // Otherwise returns best (1,1)-swap candidate v!
    int inspect_u(int s_idx, int mode, std::mt19937_64& rng, int& out_v1, int& out_v2) {
        int u = S_list[s_idx];
        int t = u / N7;
        int x = u % N7;
        const int8_t* co = COORD7[x];
        int c0[3] = {NB1_7[co[0]][0]*POW7[0], NB1_7[co[0]][1]*POW7[0], NB1_7[co[0]][2]*POW7[0]};
        int c1[3] = {NB1_7[co[1]][0]*POW7[1], NB1_7[co[1]][1]*POW7[1], NB1_7[co[1]][2]*POW7[1]};
        int c2[3] = {NB1_7[co[2]][0]*POW7[2], NB1_7[co[2]][1]*POW7[2], NB1_7[co[2]][2]*POW7[2]};
        int c3[3] = {NB1_7[co[3]][0]*POW7[3], NB1_7[co[3]][1]*POW7[3], NB1_7[co[3]][2]*POW7[3]};
        int c4[3] = {NB1_7[co[4]][0]*POW7[4], NB1_7[co[4]][1]*POW7[4], NB1_7[co[4]][2]*POW7[4]};
        int c5[3] = {NB1_7[co[5]][0]*POW7[5], NB1_7[co[5]][1]*POW7[5], NB1_7[co[5]][2]*POW7[5]};
        int c6[3] = {NB1_7[co[6]][0], NB1_7[co[6]][1], NB1_7[co[6]][2]};

        int t0 = C5_NB[t][0], t1 = C5_NB[t][1], t2 = C5_NB[t][2];
        const uint8_t* __restrict__ b0 = blk.data() + t0 * N7;
        const uint8_t* __restrict__ b1 = blk.data() + t1 * N7;
        const uint8_t* __restrict__ b2 = blk.data() + t2 * N7;

        int cands[128];
        int nc = 0;
        for (int i0 = 0; i0 < 3 && nc < 128; ++i0)
          for (int i1 = 0; i1 < 3 && nc < 128; ++i1)
            for (int i2 = 0; i2 < 3 && nc < 128; ++i2)
              for (int i3 = 0; i3 < 3 && nc < 128; ++i3) {
                  int base3 = c0[i0] + c1[i1] + c2[i2] + c3[i3];
                  for (int i4 = 0; i4 < 3 && nc < 128; ++i4) {
                      int base4 = base3 + c4[i4];
                      for (int i5 = 0; i5 < 3 && nc < 128; ++i5) {
                          int base5 = base4 + c5[i5];
                          int p0 = base5 + c6[0];
                          int p1 = base5 + c6[1];
                          int p2 = base5 + c6[2];
                          if (b0[p0] == 1) { int vv = t0*N7 + p0; if (!inS(vv) && nc < 128) cands[nc++] = vv; }
                          if (b0[p1] == 1) { int vv = t0*N7 + p1; if (!inS(vv) && nc < 128) cands[nc++] = vv; }
                          if (b0[p2] == 1) { int vv = t0*N7 + p2; if (!inS(vv) && nc < 128) cands[nc++] = vv; }
                          if (b1[p0] == 1) { int vv = t1*N7 + p0; if (!inS(vv) && nc < 128) cands[nc++] = vv; }
                          if (b1[p1] == 1) { int vv = t1*N7 + p1; if (!inS(vv) && nc < 128) cands[nc++] = vv; }
                          if (b1[p2] == 1) { int vv = t1*N7 + p2; if (!inS(vv) && nc < 128) cands[nc++] = vv; }
                          if (b2[p0] == 1) { int vv = t2*N7 + p0; if (!inS(vv) && nc < 128) cands[nc++] = vv; }
                          if (b2[p1] == 1) { int vv = t2*N7 + p1; if (!inS(vv) && nc < 128) cands[nc++] = vv; }
                          if (b2[p2] == 1) { int vv = t2*N7 + p2; if (!inS(vv) && nc < 128) cands[nc++] = vv; }
                      }
                  }
              }
        if (nc == 0) return 0;

        // Check for exact (2,1)-swap first!
        if (nc >= 2) {
            int check_lim = std::min(nc, 48);
            for (int i = 0; i < check_lim; ++i) {
                for (int j = i + 1; j < check_lim; ++j) {
                    if (!is_adj_c5_c7_7(cands[i], cands[j])) {
                        out_v1 = cands[i];
                        out_v2 = cands[j];
                        return 2; // EXACT (2,1)-SWAP FOUND!
                    }
                }
            }
        }
        // Otherwise pick best (1,1)-swap candidate
        int dummy;
        int64_t q0 = exact_Q(cnt, dummy);
        int best_v = cands[0];
        double best_sc = -1e18;
        for (int i = 0; i < nc; ++i) {
            int v = cands[i];
            int tv = v / N7;
            double sc;
            if (mode == 0) {
                // Balanced |S| mode: prefer lower-count slice + lower penalty
                sc = -0.15 * (cnt[tv] - cnt[t]) - 1.0 * get_pen(v) + (rng() & 1023) * 1e-4;
            } else if (mode == 1) {
                // Direct exact-Q gradient mode!
                int64_t dq = Q_after_swap(cnt, t, tv) - q0;
                sc = (double)dq - 12.0 * get_pen(v) + (rng() & 1023) * 1e-3;
            } else {
                // Medium [2,2,3,2,3] target bias (slices 0,1,3 ~ 2/12; slices 2,4 ~ 3/12)
                static const double tgt[5] = {2.0/12.0, 2.0/12.0, 3.0/12.0, 2.0/12.0, 3.0/12.0};
                double tot = std::max(1, (int)S_list.size());
                double err_before = std::abs(cnt[t]/tot - tgt[t]) + std::abs(cnt[tv]/tot - tgt[tv]);
                double err_after  = std::abs((cnt[t]-1)/tot - tgt[t]) + std::abs((cnt[tv]+1)/tot - tgt[tv]);
                int64_t dq = Q_after_swap(cnt, t, tv) - q0;
                sc = 0.5 * (double)dq + 5000.0 * (err_before - err_after) - 10.0 * get_pen(v) + (rng() & 1023) * 1e-3;
            }
            if (sc > best_sc) { best_sc = sc; best_v = v; }
        }
        out_v1 = best_v;
        return 1;
    }

    bool verify() const {
        // Fast exact check: for every v in S_list, check blk[v] == 0 and no duplicates!
        for (int v : S_list) {
            if (!inS(v) || blk[v] != 0) return false;
        }
        int sum_c = cnt[0] + cnt[1] + cnt[2] + cnt[3] + cnt[4];
        return sum_c == (int)S_list.size();
    }
};

struct SeedSpec {
    std::string tag;
    int mode; // 0=balanced |S|, 1=exact Q, 2=medium [2,2,3,2,3]
    std::vector<int> verts;
};

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr, "Usage: %s <seeds.txt> <out.json> <sec_budget>\n", argv[0]);
        return 1;
    }
    init_tables();
    double sec_budget = std::atof(argv[3]);

    std::ifstream ifs(argv[1]);
    int n_seeds = 0;
    ifs >> n_seeds;
    std::vector<SeedSpec> seeds(n_seeds);
    for (int i = 0; i < n_seeds; ++i) {
        int m;
        ifs >> seeds[i].tag >> seeds[i].mode >> m;
        seeds[i].verts.resize(m);
        for (int j = 0; j < m; ++j) ifs >> seeds[i].verts[j];
    }
    std::printf("Loaded %d seeds for C_5 x C_7^7 forge (budget=%.1fs, 12T)...\n", n_seeds, sec_budget);
    std::fflush(stdout);

    struct WorkerOut {
        std::string tag;
        int mode;
        int start_sz;
        int64_t start_Q;
        int best_sz;
        int64_t best_Q;
        int best_cnt[5];
        int max_adj;
        long long moves;
        long long swaps21;
        std::vector<int> best_verts;
    };
    std::vector<WorkerOut> outs(n_seeds);

    auto t_g0 = std::chrono::steady_clock::now();
    #pragma omp parallel for schedule(static, 1) num_threads(12)
    for (int w = 0; w < n_seeds; ++w) {
        std::mt19937_64 rng(0xC5C77001ULL ^ (uint64_t)(w + 1) * 0x9e3779b97f4a7c15ULL);
        Worker wk;
        wk.reset();
        for (int v : seeds[w].verts) {
            if (v >= 0 && v < NTOT && !wk.inS(v) && wk.blk[v] == 0) {
                wk.add_v(v);
            }
        }
        wk.full_free_fill(rng, seeds[w].mode);

        int bu;
        int64_t cur_Q = exact_Q(wk.cnt, bu);
        int start_sz = (int)wk.S_list.size();
        int64_t start_Q = cur_Q;

        int best_sz = start_sz;
        int64_t best_Q = start_Q;
        int best_cnt[5]; std::memcpy(best_cnt, wk.cnt, sizeof(best_cnt));
        std::vector<int> best_verts = wk.S_list;

        auto t0 = std::chrono::steady_clock::now();
        double last_log = 0.0;
        long long moves = 0, swaps21 = 0;
        int stag = 0;
        int mode = seeds[w].mode;

        while (true) {
            if ((moves & 511) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= sec_budget) break;
                if (el - last_log >= 30.0) {
                    last_log = el;
                    int madj = 0;
                    for (int i = 0; i < 5; ++i) madj = std::max(madj, best_cnt[i] + best_cnt[(i + 1) % 5]);
                    #pragma omp critical
                    {
                        std::printf("  [t=%5.1fs] w=%2d (%-16s m=%d): cur=%d (Q=%lld) | best=%d (Q=%lld, %.2f%%, max_adj=%d, 21sw=%lld, mv=%lld)\n",
                                    el, w, seeds[w].tag.c_str(), mode, (int)wk.S_list.size(), (long long)exact_Q(wk.cnt, bu),
                                    best_sz, (long long)best_Q, 100.0 * best_Q / 15236411.0, madj, swaps21, moves);
                        std::fflush(stdout);
                    }
                }
            }

            if (wk.S_list.empty()) break;
            // Sample 1 vertex from S_list (preferring higher penalty / lower Q contribution!)
            int s_idx = (int)(rng() % wk.S_list.size());
            int v1 = -1, v2 = -1;
            int res = wk.inspect_u(s_idx, mode, rng, v1, v2);
            if (res == 2) {
                // EXACT (2,1)-SWAP!
                int u = wk.S_list[s_idx];
                wk.rem_v_idx(s_idx);
                wk.add_v(v1);
                wk.add_v(v2);
                wk.drain_free(rng, mode);
                wk.inc_pen(u);
                ++swaps21;
                ++moves;
                int64_t qn = exact_Q(wk.cnt, bu);
                int szn = (int)wk.S_list.size();
                bool better = (mode == 0) ? (szn > best_sz || (szn == best_sz && qn > best_Q)) : (qn > best_Q);
                if (qn > best_Q || (mode == 0 && szn > best_sz)) {
                    if (qn > best_Q) {
                        best_Q = qn;
                        best_sz = szn;
                        std::memcpy(best_cnt, wk.cnt, sizeof(best_cnt));
                        best_verts = wk.S_list;
                    } else if (mode == 0 && szn > best_sz) {
                        best_sz = szn;
                        best_Q = qn;
                        std::memcpy(best_cnt, wk.cnt, sizeof(best_cnt));
                        best_verts = wk.S_list;
                    }
                    stag = 0;
                }
            } else if (res == 1) {
                int u = wk.S_list[s_idx];
                // Accept (1,1)-swap (if mode==1 and severe Q drop > 4000, reject 75% of time to preserve Q basin!)
                int64_t q_old = exact_Q(wk.cnt, bu);
                int64_t q_new = Q_after_swap(wk.cnt, u / N7, v1 / N7);
                bool accept = true;
                if (mode == 1 && q_new < q_old - 3500 && (rng() & 3) != 0) accept = false;
                if (accept) {
                    wk.rem_v_idx(s_idx);
                    wk.add_v(v1);
                    wk.drain_free(rng, mode);
                    wk.inc_pen(u);
                    ++moves;
                    ++stag;
                    int64_t qn = exact_Q(wk.cnt, bu);
                    int szn = (int)wk.S_list.size();
                    if (qn > best_Q) {
                        best_Q = qn;
                        best_sz = szn;
                        std::memcpy(best_cnt, wk.cnt, sizeof(best_cnt));
                        best_verts = wk.S_list;
                        stag = 0;
                    } else if (mode == 0 && szn > best_sz) {
                        best_sz = szn;
                        best_Q = qn;
                        std::memcpy(best_cnt, wk.cnt, sizeof(best_cnt));
                        best_verts = wk.S_list;
                        stag = 0;
                    }
                } else {
                    ++moves;
                    ++stag;
                }
            } else {
                ++moves;
                ++stag;
            }

            if ((moves & 32767) == 0) wk.decay_pen();

            // Periodic spatial cluster kick on stagnation!
            if (stag >= 2500) {
                // Reload best 35% of the time if drifted far
                if ((rng() % 100) < 35 && (int)wk.S_list.size() < best_sz - 12) {
                    wk.reset();
                    for (int v : best_verts) wk.add_v(v);
                }
                // Drop 6..18 vertices in a local spatial region (same coordinate band!) and refill
                int drop_k = 6 + (int)(rng() % 14);
                int c_v = wk.S_list[rng() % wk.S_list.size()];
                int ax1 = rng() % 7, ax2 = rng() % 7;
                int v_c1 = COORD7[c_v % N7][ax1], v_c2 = COORD7[c_v % N7][ax2];
                int dropped = 0;
                for (int tries = 0; tries < 200 && dropped < drop_k && wk.S_list.size() > 100; ++tries) {
                    int idx = (int)(rng() % wk.S_list.size());
                    int v = wk.S_list[idx];
                    int d1 = (COORD7[v % N7][ax1] - v_c1 + 7) % 7;
                    int d2 = (COORD7[v % N7][ax2] - v_c2 + 7) % 7;
                    if ((d1 <= 1 || d1 == 6) && (d2 <= 1 || d2 == 6)) {
                        wk.rem_v_idx(idx);
                        ++dropped;
                    }
                }
                while (dropped < drop_k && wk.S_list.size() > 100) {
                    wk.rem_v_idx((int)(rng() % wk.S_list.size()));
                    ++dropped;
                }
                wk.drain_free(rng, mode);
                stag = 0;
            }
        }

        // Final verification on best_verts
        wk.reset();
        for (int v : best_verts) {
            if (wk.inS(v) || wk.blk[v] != 0) {
                std::fprintf(stderr, "ERROR: INVALID BEST WITNESS ON WORKER %d!\n", w);
                std::exit(1);
            }
            wk.add_v(v);
        }
        wk.full_free_fill(rng, mode);
        best_verts = wk.S_list;
        best_sz = (int)wk.S_list.size();
        best_Q = exact_Q(wk.cnt, bu);
        std::memcpy(best_cnt, wk.cnt, sizeof(best_cnt));

        int madj = 0;
        for (int i = 0; i < 5; ++i) madj = std::max(madj, best_cnt[i] + best_cnt[(i + 1) % 5]);

        outs[w].tag = seeds[w].tag;
        outs[w].mode = mode;
        outs[w].start_sz = start_sz;
        outs[w].start_Q = start_Q;
        outs[w].best_sz = best_sz;
        outs[w].best_Q = best_Q;
        std::memcpy(outs[w].best_cnt, best_cnt, sizeof(best_cnt));
        outs[w].max_adj = madj;
        outs[w].moves = moves;
        outs[w].swaps21 = swaps21;
        outs[w].best_verts = best_verts;
    }

    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_g0).count();
    int best_Q_w = 0, best_S_w = 0;
    for (int w = 0; w < n_seeds; ++w) {
        if (outs[w].best_Q > outs[best_Q_w].best_Q) best_Q_w = w;
        if (outs[w].best_sz > outs[best_S_w].best_sz) best_S_w = w;
    }

    std::printf("\n=== STRIKE C2 (C_5 x C_7^7) PRE-FLIGHT SUMMARY (%.2fs, 12T) ===\n", wall);
    for (int w = 0; w < n_seeds; ++w) {
        const auto& o = outs[w];
        double r14 = std::pow((double)o.best_Q, 1.0 / 14.0);
        std::printf("  w=%2d %-18s m=%d | start=%4d (Q=%8lld) -> best=%4d (Q=%8lld, %.2f%%, r14=%.6f) slices=[%d,%d,%d,%d,%d] max_adj=%d 21sw=%lld mv=%lld\n",
                    w, o.tag.c_str(), o.mode, o.start_sz, (long long)o.start_Q, o.best_sz, (long long)o.best_Q,
                    100.0 * o.best_Q / 15236411.0, r14,
                    o.best_cnt[0], o.best_cnt[1], o.best_cnt[2], o.best_cnt[3], o.best_cnt[4],
                    o.max_adj, o.swaps21, o.moves);
    }

    // Write JSON summary + exact witnesses of BOTH best_Q_w and best_S_w!
    std::ofstream ofs(argv[2]);
    ofs << "{\n  \"elapsed_sec\": " << wall
        << ",\n  \"target_Q\": 15236411"
        << ",\n  \"best_Q_worker\": " << best_Q_w
        << ",\n  \"best_Q\": " << outs[best_Q_w].best_Q
        << ",\n  \"best_Q_rate14\": " << std::pow((double)outs[best_Q_w].best_Q, 1.0 / 14.0)
        << ",\n  \"best_S_worker\": " << best_S_w
        << ",\n  \"best_S\": " << outs[best_S_w].best_sz
        << ",\n  \"workers\": [\n";
    for (int w = 0; w < n_seeds; ++w) {
        const auto& o = outs[w];
        if (w > 0) ofs << ",\n";
        ofs << "    {\"w\": " << w << ", \"tag\": \"" << o.tag << "\", \"mode\": " << o.mode
            << ", \"start_sz\": " << o.start_sz << ", \"start_Q\": " << o.start_Q
            << ", \"best_sz\": " << o.best_sz << ", \"best_Q\": " << o.best_Q
            << ", \"rate14\": " << std::pow((double)o.best_Q, 1.0 / 14.0)
            << ", \"slices\": [" << o.best_cnt[0] << "," << o.best_cnt[1] << "," << o.best_cnt[2] << "," << o.best_cnt[3] << "," << o.best_cnt[4] << "]"
            << ", \"max_adj\": " << o.max_adj << ", \"swaps21\": " << o.swaps21 << ", \"moves\": " << o.moves << "}";
    }
    ofs << "\n  ],\n  \"champion_Q_verts\": [";
    for (size_t i = 0; i < outs[best_Q_w].best_verts.size(); ++i) {
        if (i) ofs << ",";
        ofs << outs[best_Q_w].best_verts[i];
    }
    ofs << "],\n  \"champion_S_verts\": [";
    for (size_t i = 0; i < outs[best_S_w].best_verts.size(); ++i) {
        if (i) ofs << ",";
        ofs << outs[best_S_w].best_verts[i];
    }
    ofs << "]\n}\n";
    ofs.close();
    return 0;
}
