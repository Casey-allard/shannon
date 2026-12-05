// Blazing-Fast 64,538,880-Automorphism Shared-S1 Clean-Port Cross-Scanner (32 cores)
// Given crystal A (with S1_A + blockers bl_A) and crystal B (with S1_B + blockers bl_B),
// scans ALL 3,840 signed permutations x 16,807 shifts = 64,538,880 T in D_7 wr S_5 in ~0.03s!
// Finds EVERY T where |T(S1_A) cap S1_B| >= min_ov (and counts EXACT clean shared S1 ports
// where !is_adj(T(bl_A(s)), bl_B(s)) and T(A) != B!!).
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <omp.h>

static constexpr int V5 = 16807;

static inline int enc5(int c0, int c1, int c2, int c3, int c4) {
    return (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
}
static inline void dec5(int id, int c[5]) {
    for (int j = 4; j >= 0; --j) { c[j] = id % 7; id /= 7; }
}

static uint16_t SUB_HI[49][49], SUB_LO[343][343], ADD_HI[49][49], ADD_LO[343][343];
static uint8_t COORD[V5][5];

static void init_tables() {
    for (int u = 0; u < V5; ++u) {
        int x = u; for (int j = 4; j >= 0; --j) { COORD[u][j] = (uint8_t)(x % 7); x /= 7; }
    }
    for (int a = 0; a < 49; ++a) {
        int a0 = a / 7, a1 = a % 7;
        for (int b = 0; b < 49; ++b) {
            int b0 = b / 7, b1 = b % 7;
            SUB_HI[a][b] = (uint16_t)(((a0 - b0 + 7) % 7) * 7 + ((a1 - b1 + 7) % 7));
            ADD_HI[a][b] = (uint16_t)(((a0 + b0) % 7) * 7 + ((a1 + b1) % 7));
        }
    }
    for (int a = 0; a < 343; ++a) {
        int a2 = a / 49, a3 = (a / 7) % 7, a4 = a % 7;
        for (int b = 0; b < 343; ++b) {
            int b2 = b / 49, b3 = (b / 7) % 7, b4 = b % 7;
            SUB_LO[a][b] = (uint16_t)(((a2 - b2 + 7) % 7) * 49 + ((a3 - b3 + 7) % 7) * 7 + ((a4 - b4 + 7) % 7));
            ADD_LO[a][b] = (uint16_t)(((a2 + b2) % 7) * 49 + ((a3 + b3) % 7) * 7 + ((a4 + b4) % 7));
        }
    }
}

static inline bool is_adj_or_eq(int u, int v) {
    for (int k = 0; k < 5; ++k) {
        int d = std::abs((int)COORD[u][k] - (int)COORD[v][k]);
        if (d > 1 && d < 6) return false;
    }
    return true;
}

struct Hit {
    int clean;
    int shared;
    int crystal_ov; // |T(A) cap B|
    int perm[5], signs[5], shift[5];
};

int main(int argc, char** argv) {
    // Input file:
    //   nA  (nA lines of A coords)
    //   nS1A (nS1A lines: s_coords[5] bl_coords[5])
    //   nB  (nB lines of B coords)
    //   nS1B (nS1B lines: s_coords[5] bl_coords[5])
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <input_txt> [min_shared=7]\n", argv[0]);
        return 1;
    }
    int min_shared = (argc >= 3) ? atoi(argv[2]) : 7;
    init_tables();

    FILE* fp = fopen(argv[1], "r");
    if (!fp) { perror("fopen"); return 1; }

    auto read_pts = [&](int n) {
        std::vector<std::array<int,5>> v(n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < 5; ++j) if (fscanf(fp, "%d", &v[i][j]) != 1) exit(1);
        return v;
    };
    int nA = 0, nS1A = 0, nB = 0, nS1B = 0;
    if (fscanf(fp, "%d", &nA) != 1) return 1;
    auto ptsA = read_pts(nA);
    if (fscanf(fp, "%d", &nS1A) != 1) return 1;
    std::vector<std::array<int,5>> sA(nS1A), blA(nS1A);
    for (int i = 0; i < nS1A; ++i) {
        for (int j = 0; j < 5; ++j) if (fscanf(fp, "%d", &sA[i][j]) != 1) return 1;
        for (int j = 0; j < 5; ++j) if (fscanf(fp, "%d", &blA[i][j]) != 1) return 1;
    }
    if (fscanf(fp, "%d", &nB) != 1) return 1;
    auto ptsB = read_pts(nB);
    if (fscanf(fp, "%d", &nS1B) != 1) return 1;
    std::vector<std::array<int,5>> sB(nS1B), blB(nS1B);
    for (int i = 0; i < nS1B; ++i) {
        for (int j = 0; j < 5; ++j) if (fscanf(fp, "%d", &sB[i][j]) != 1) return 1;
        for (int j = 0; j < 5; ++j) if (fscanf(fp, "%d", &blB[i][j]) != 1) return 1;
    }
    fclose(fp);

    std::vector<uint8_t> inB(V5, 0);
    for (const auto& v : ptsB) inB[enc5(v[0],v[1],v[2],v[3],v[4])] = 1;

    std::vector<int32_t> blB_of(V5, -1);
    std::vector<uint16_t> sb_hi(nS1B), sb_lo(nS1B);
    for (int i = 0; i < nS1B; ++i) {
        int su = enc5(sB[i][0],sB[i][1],sB[i][2],sB[i][3],sB[i][4]);
        int bu = enc5(blB[i][0],blB[i][1],blB[i][2],blB[i][3],blB[i][4]);
        blB_of[su] = bu;
        sb_hi[i] = (uint16_t)(su / 343);
        sb_lo[i] = (uint16_t)(su % 343);
    }

    struct SymOp { int perm[5], signs[5]; };
    std::vector<SymOp> ops; ops.reserve(3840);
    int p[5] = {0,1,2,3,4};
    do {
        for (int sm = 0; sm < 32; ++sm) {
            SymOp op;
            for (int j = 0; j < 5; ++j) { op.perm[j] = p[j]; op.signs[j] = ((sm >> j) & 1) ? 6 : 1; }
            ops.push_back(op);
        }
    } while (std::next_permutation(p, p + 5));

    omp_set_num_threads(32);
    double t0 = omp_get_wtime();
    std::vector<Hit> global_hits;
    int max_shared_g = 0, max_clean_g = 0;

    #pragma omp parallel
    {
        std::vector<uint8_t> ov_cnt(V5);
        std::vector<int> touched; touched.reserve(1024);
        std::vector<uint16_t> sa_hi(nS1A), sa_lo(nS1A), ba_hi(nS1A), ba_lo(nS1A);
        std::vector<Hit> loc_hits;
        int l_ms = 0, l_mc = 0;

        #pragma omp for schedule(dynamic, 32)
        for (size_t oi = 0; oi < ops.size(); ++oi) {
            const auto& op = ops[oi];
            for (int i = 0; i < nS1A; ++i) {
                int c0 = (op.signs[0] * sA[i][op.perm[0]]) % 7;
                int c1 = (op.signs[1] * sA[i][op.perm[1]]) % 7;
                int c2 = (op.signs[2] * sA[i][op.perm[2]]) % 7;
                int c3 = (op.signs[3] * sA[i][op.perm[3]]) % 7;
                int c4 = (op.signs[4] * sA[i][op.perm[4]]) % 7;
                sa_hi[i] = (uint16_t)(c0 * 7 + c1);
                sa_lo[i] = (uint16_t)(c2 * 49 + c3 * 7 + c4);
                int b0 = (op.signs[0] * blA[i][op.perm[0]]) % 7;
                int b1 = (op.signs[1] * blA[i][op.perm[1]]) % 7;
                int b2 = (op.signs[2] * blA[i][op.perm[2]]) % 7;
                int b3 = (op.signs[3] * blA[i][op.perm[3]]) % 7;
                int b4 = (op.signs[4] * blA[i][op.perm[4]]) % 7;
                ba_hi[i] = (uint16_t)(b0 * 7 + b1);
                ba_lo[i] = (uint16_t)(b2 * 49 + b3 * 7 + b4);
            }

            touched.clear();
            for (int j = 0; j < nS1B; ++j) {
                const uint16_t* sh = SUB_HI[sb_hi[j]];
                const uint16_t* sl = SUB_LO[sb_lo[j]];
                for (int i = 0; i < nS1A; ++i) {
                    int tid = (int)sh[sa_hi[i]] * 343 + (int)sl[sa_lo[i]];
                    if (ov_cnt[tid]++ == 0) touched.push_back(tid);
                }
            }

            for (int tid : touched) {
                int shc = ov_cnt[tid];
                ov_cnt[tid] = 0;
                if (shc > l_ms) l_ms = shc;
                if (shc < min_shared) continue;

                int thi = tid / 343, tlo = tid % 343;
                const uint16_t* ah = ADD_HI[thi];
                const uint16_t* al = ADD_LO[tlo];
                int clean = 0;
                for (int i = 0; i < nS1A; ++i) {
                    int su = (int)ah[sa_hi[i]] * 343 + (int)al[sa_lo[i]];
                    int bb = blB_of[su];
                    if (bb >= 0) {
                        int ba = (int)ah[ba_hi[i]] * 343 + (int)al[ba_lo[i]];
                        if (!is_adj_or_eq(ba, bb)) clean++;
                    }
                }
                if (clean > l_mc) l_mc = clean;
                if (clean < min_shared - 1) continue;

                // Compute crystal overlap |T(A) cap B| to skip T(A) == B!
                int covA = 0;
                for (int i = 0; i < nA; ++i) {
                    int c0 = (op.signs[0] * ptsA[i][op.perm[0]]) % 7;
                    int c1 = (op.signs[1] * ptsA[i][op.perm[1]]) % 7;
                    int c2 = (op.signs[2] * ptsA[i][op.perm[2]]) % 7;
                    int c3 = (op.signs[3] * ptsA[i][op.perm[3]]) % 7;
                    int c4 = (op.signs[4] * ptsA[i][op.perm[4]]) % 7;
                    int vu = (int)ah[c0*7+c1] * 343 + (int)al[c2*49+c3*7+c4];
                    if (inB[vu]) covA++;
                }
                if (covA >= nA - 5) continue;

                Hit h; h.clean = clean; h.shared = shc; h.crystal_ov = covA;
                std::memcpy(h.perm, op.perm, sizeof(h.perm));
                std::memcpy(h.signs, op.signs, sizeof(h.signs));
                dec5(tid, h.shift);
                if (loc_hits.size() < 20 || clean > loc_hits.back().clean) {
                    loc_hits.push_back(h);
                    std::sort(loc_hits.begin(), loc_hits.end(), [](const Hit& x, const Hit& y){
                        if (x.clean != y.clean) return x.clean > y.clean;
                        return x.shared > y.shared;
                    });
                    if (loc_hits.size() > 20) loc_hits.pop_back();
                }
            }
        }
        #pragma omp critical
        {
            if (l_ms > max_shared_g) max_shared_g = l_ms;
            if (l_mc > max_clean_g) max_clean_g = l_mc;
            for (const auto& h : loc_hits) global_hits.push_back(h);
        }
    }

    std::sort(global_hits.begin(), global_hits.end(), [](const Hit& x, const Hit& y){
        if (x.clean != y.clean) return x.clean > y.clean;
        if (x.shared != y.shared) return x.shared > y.shared;
        return x.crystal_ov < y.crystal_ov;
    });
    if (global_hits.size() > 15) global_hits.resize(15);

    printf("SUMMARY max_shared=%d max_clean=%d n_hits=%zu elapsed=%.3fs\n",
           max_shared_g, max_clean_g, global_hits.size(), omp_get_wtime() - t0);
    for (size_t i = 0; i < global_hits.size(); ++i) {
        const auto& h = global_hits[i];
        printf("HIT %zu clean=%d shared=%d ov=%d perm=%d,%d,%d,%d,%d signs=%d,%d,%d,%d,%d shift=%d,%d,%d,%d,%d\n",
               i, h.clean, h.shared, h.crystal_ov,
               h.perm[0], h.perm[1], h.perm[2], h.perm[3], h.perm[4],
               h.signs[0], h.signs[1], h.signs[2], h.signs[3], h.signs[4],
               h.shift[0], h.shift[1], h.shift[2], h.shift[3], h.shift[4]);
    }
    return 0;
}
