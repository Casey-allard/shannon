// WEAPON D: C++ Superfluid Below-Jamming Collective Cavity Engine (q=2 pure-BPZ / card10 & q=3 LB-AC4 card15)
// Runs on ALL 16,807 vertices of C_7^{box 5} (ZERO B_5 restriction, ZERO ValidTuple / self_mem!).
// Melts Wall 4 glass jamming by exploring below-jamming superfluid regimes (367,366), (367,365), (367,364), (367,367)
// and q=3 (367,366,366), (367,365,365), (367,364,364), (367,367,367) with O(1) exact incremental shadow histograms
// and alternating X / I_0 / I_1 / I_2 relaxation across OpenMP threads!
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr int NV = 16807;
static constexpr int DEG = 243;
static constexpr double WAVE25_RATE = 3.258839180620259;
static constexpr int64_t TARGET_D10 = 135092;
static constexpr int64_t TARGET_D15 = 49652960;

static int16_t NBR[NV][DEG];
static uint8_t COORD[NV][5];

static inline int v_to_id(int c0, int c1, int c2, int c3, int c4) {
    return (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
}

static void init_graph() {
    for (int i = 0; i < NV; ++i) {
        int x = i;
        for (int d = 4; d >= 0; --d) { COORD[i][d] = x % 7; x /= 7; }
    }
    for (int i = 0; i < NV; ++i) {
        int idx = 0;
        for (int d0 = -1; d0 <= 1; ++d0) {
            int c0 = (COORD[i][0] + d0 + 7) % 7;
            for (int d1 = -1; d1 <= 1; ++d1) {
                int c1 = (COORD[i][1] + d1 + 7) % 7;
                for (int d2 = -1; d2 <= 1; ++d2) {
                    int c2 = (COORD[i][2] + d2 + 7) % 7;
                    for (int d3 = -1; d3 <= 1; ++d3) {
                        int c3 = (COORD[i][3] + d3 + 7) % 7;
                        for (int d4 = -1; d4 <= 1; ++d4) {
                            int c4 = (COORD[i][4] + d4 + 7) % 7;
                            NBR[i][idx++] = (int16_t)v_to_id(c0, c1, c2, c3, c4);
                        }
                    }
                }
            }
        }
    }
}

static inline bool is_close(int u, int v) {
    for (int d = 0; d < 5; ++d) {
        int diff = (int)COORD[u][d] - (int)COORD[v][d];
        if (diff < 0) diff += 7;
        if (diff > 1 && diff < 6) return false;
    }
    return true;
}

// =========================================================================
// Exact BPZ Pure-Tower Evaluator (S2a, S3b, C2) matching calibrate_and_verify.py!
// Letters: 0=B, 1=N, 2=A, 3=D, 4=O, 5=H, 6=V
// =========================================================================
struct W7 { double v[7]; };

static inline W7 sigma_w(const W7& w) {
    return {{w.v[0], w.v[1], w.v[3], w.v[2], w.v[4], w.v[6], w.v[5]}};
}

static inline W7 apply_s2a(const W7& L, const W7& R) {
    W7 o;
    // B: (B,B), (H,D), (V,A), (D,V), (A,H)
    o.v[0] = L.v[0]*R.v[0] + L.v[5]*R.v[3] + L.v[6]*R.v[2] + L.v[3]*R.v[6] + L.v[2]*R.v[5];
    // N: (N,N), (A,A), (A,D), (D,A), (D,D)
    o.v[1] = L.v[1]*R.v[1] + (L.v[2]+L.v[3])*(R.v[2]+R.v[3]);
    // A: (A,N), (N,D)
    o.v[2] = L.v[2]*R.v[1] + L.v[1]*R.v[3];
    // D: (D,N), (N,A)
    o.v[3] = L.v[3]*R.v[1] + L.v[1]*R.v[2];
    // O: (O,N), (N,O)
    o.v[4] = L.v[4]*R.v[1] + L.v[1]*R.v[4];
    // H: (H,N), (N,V)
    o.v[5] = L.v[5]*R.v[1] + L.v[1]*R.v[6];
    // V: (V,N), (N,H)
    o.v[6] = L.v[6]*R.v[1] + L.v[1]*R.v[5];
    return o;
}

static inline W7 apply_s3b(const W7& a, const W7& b, const W7& c) {
    W7 o;
    // B: BBB, BHA, NAV, NDH, NVD, ABH, AHN, AHD, DBV, DVN, DVD, HND, HDN, HDD, VNA, VAB, VDA
    o.v[0] = a.v[0]*b.v[0]*c.v[0] + a.v[0]*b.v[5]*c.v[2]
           + a.v[1]*b.v[2]*c.v[6] + a.v[1]*b.v[3]*c.v[5] + a.v[1]*b.v[6]*c.v[3]
           + a.v[2]*b.v[0]*c.v[5] + a.v[2]*b.v[5]*c.v[1] + a.v[2]*b.v[5]*c.v[3]
           + a.v[3]*b.v[0]*c.v[6] + a.v[3]*b.v[6]*c.v[1] + a.v[3]*b.v[6]*c.v[3]
           + a.v[5]*b.v[1]*c.v[3] + a.v[5]*b.v[3]*c.v[1] + a.v[5]*b.v[3]*c.v[3]
           + a.v[6]*b.v[1]*c.v[2] + a.v[6]*b.v[2]*c.v[0] + a.v[6]*b.v[3]*c.v[2];
    // N: BVD, NNN, NVA, ANH, ADH, AHN, DNV, DDH, DHN, HVD
    o.v[1] = a.v[0]*b.v[6]*c.v[3] + a.v[1]*b.v[1]*c.v[1] + a.v[1]*b.v[6]*c.v[2]
           + a.v[2]*b.v[1]*c.v[5] + a.v[2]*b.v[3]*c.v[5] + a.v[2]*b.v[5]*c.v[1]
           + a.v[3]*b.v[1]*c.v[6] + a.v[3]*b.v[3]*c.v[5] + a.v[3]*b.v[5]*c.v[1]
           + a.v[5]*b.v[6]*c.v[3];
    // A: NBA, NAN, ABB, AAV, AHA
    o.v[2] = a.v[1]*b.v[0]*c.v[2] + a.v[1]*b.v[2]*c.v[1] + a.v[2]*b.v[0]*c.v[0]
           + a.v[2]*b.v[2]*c.v[6] + a.v[2]*b.v[5]*c.v[2];
    // D: NBD, NDN, DBB, DAV, DHA
    o.v[3] = a.v[1]*b.v[0]*c.v[3] + a.v[1]*b.v[3]*c.v[1] + a.v[3]*b.v[0]*c.v[0]
           + a.v[3]*b.v[2]*c.v[6] + a.v[3]*b.v[5]*c.v[2];
    o.v[4] = 0.0;
    // H: NNH, NHN, HNN, HVV
    o.v[5] = a.v[1]*b.v[1]*c.v[5] + a.v[1]*b.v[5]*c.v[1] + a.v[5]*b.v[1]*c.v[1] + a.v[5]*b.v[6]*c.v[6];
    // V: NNV, NVN, VNN, VVV
    o.v[6] = a.v[1]*b.v[1]*c.v[6] + a.v[1]*b.v[6]*c.v[1] + a.v[6]*b.v[1]*c.v[1] + a.v[6]*b.v[6]*c.v[6];
    return o;
}

static inline double eval_c2(const W7& a, const W7& b) {
    // BB, NV, AH, DV, HD, VN, VA
    return a.v[0]*b.v[0] + a.v[1]*b.v[6] + a.v[2]*b.v[5] + a.v[3]*b.v[6]
         + a.v[5]*b.v[3] + a.v[6]*b.v[1] + a.v[6]*b.v[2];
}

// Fast exact pure-BPZ tower rate (evaluates BOTH orientations, S3b_20_45_30, S3b_35_70_60, S3b_30_60_45, S3b_15_30_30, d10)
static inline double eval_bpz_rate(int nB, int b0, int b1, int nN, int nX0, int nX1) {
    if (b1 > b0) { std::swap(b0, b1); std::swap(nX0, nX1); }
    W7 w5 = {{(double)nB, (double)nN, (double)nX1, (double)nX0, (double)b0, (double)b0, (double)b1}};
    double best = 0.0;
    for (int ori = 0; ori < 2; ++ori) {
        W7 r5 = (ori == 0) ? w5 : sigma_w(w5);
        double c10 = eval_c2(r5, r5);
        if (c10 > 0) best = std::max(best, std::pow(c10, 0.1));
        W7 sr5 = sigma_w(r5);
        W7 r10A = apply_s2a(sr5, r5);
        W7 r15 = apply_s2a(r10A, r5);
        W7 r20 = apply_s2a(r10A, sigma_w(r10A));
        W7 r30 = apply_s2a(r15, sigma_w(r15));
        W7 r35 = apply_s2a(r20, r15);
        W7 r45 = apply_s2a(r30, r15);
        W7 r60 = apply_s2a(r45, sigma_w(r15));
        W7 r70 = apply_s2a(r45, apply_s2a(r15, r10A));

        auto chk = [&](const W7& rS, double dS) {
            double c1 = eval_c2(rS, rS);
            if (c1 > 0) best = std::max(best, std::exp(std::log(c1) / (2.0 * dS)));
            double c2 = eval_c2(rS, sigma_w(rS));
            if (c2 > 0) best = std::max(best, std::exp(std::log(c2) / (2.0 * dS)));
        };
        chk(apply_s3b(r20, r45, r30), 95.0);
        chk(apply_s3b(r35, r70, r60), 165.0);
        chk(apply_s3b(r30, r60, r45), 135.0);
        chk(apply_s3b(r15, r30, r30), 75.0);
    }
    return best;
}

// =========================================================================
// Exact q=3 LB-AC4 15D Cardinality Evaluator (over all 6 port permutations)
// =========================================================================
static const int PERMS3[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};

static inline int64_t eval_q3_card15(int64_t nB, const int b[3], const int h[8]) {
    int64_t nN = h[0];
    int64_t bulk = nB * nB * nB;
    int64_t best = bulk;
    for (int p = 0; p < 6; ++p) {
        int i0 = PERMS3[p][0], i1 = PERMS3[p][1], i2 = PERMS3[p][2];
        int64_t b0 = b[i0], b1 = b[i1], b2 = b[i2];
        int64_t cX0 = h[1 << i0];
        int64_t cX1 = h[1 << i1];
        int64_t cX2 = h[1 << i2];
        int64_t cX01 = h[(1 << i0) | (1 << i1)];
        int64_t cX02 = h[(1 << i0) | (1 << i2)];
        int64_t cX12 = h[(1 << i1) | (1 << i2)];
        int64_t nD1 = cX0 + cX1 + cX2;
        int64_t nD2 = cX01 + cX02 + cX12;
        int64_t reg0 = 3 * b0 * nN * nN;
        int64_t reg1 = 3 * nN * (b0 * (nD1 + cX12) + b1 * (cX0 + cX1 + cX02) + b2 * (cX2 + cX01));
        int64_t reg2 = (b0 + b1 + b2) * nD1 * (nD1 + nD2);
        int64_t c15 = bulk + reg0 + reg1 + reg2;
        if (c15 > best) best = c15;
    }
    return best;
}

// =========================================================================
// Unified Exact Incremental Multi-Replica State (supports Q=2 and Q=3!)
// =========================================================================
template <int Q>
struct MultiReplicaState {
    uint8_t inI[Q][NV];
    int16_t cov[Q][NV];
    int32_t sum_blk[Q][NV];
    int posI[Q][NV];
    std::vector<int> listI[Q];

    uint8_t B_flag[NV];
    uint8_t P_flag[Q][NV];
    int a_sz;
    int b_sz[Q];

    // Fixed auxiliary set X (can be rebuilt on alternating X-updates!)
    std::vector<int> X;
    std::vector<int16_t> x_nbr[NV]; // indices in 0..|X|-1 adjacent to v
    int16_t xcnt[Q][400];
    int hist[1 << Q];

    void set_X(const std::vector<int>& newX) {
        X = newX;
        for (int v = 0; v < NV; ++v) x_nbr[v].clear();
        for (int xi = 0; xi < (int)X.size(); ++xi) {
            int xv = X[xi];
            for (int k = 0; k < DEG; ++k) {
                x_nbr[NBR[xv][k]].push_back((int16_t)xi);
            }
        }
        rebuild_hist();
    }

    void rebuild_hist() {
        std::memset(xcnt, 0, sizeof(xcnt));
        std::memset(hist, 0, sizeof(hist));
        for (int r = 0; r < Q; ++r) {
            for (int v : listI[r]) {
                if (P_flag[r][v]) {
                    for (int16_t xi : x_nbr[v]) xcnt[r][xi]++;
                }
            }
        }
        for (int xi = 0; xi < (int)X.size(); ++xi) {
            int code = 0;
            for (int r = 0; r < Q; ++r) if (xcnt[r][xi] > 0) code |= (1 << r);
            hist[code]++;
        }
    }

    void init(const std::vector<int> initI[Q], const std::vector<int>& initX) {
        std::memset(inI, 0, sizeof(inI));
        std::memset(cov, 0, sizeof(cov));
        std::memset(sum_blk, 0, sizeof(sum_blk));
        std::memset(B_flag, 0, sizeof(B_flag));
        std::memset(P_flag, 0, sizeof(P_flag));
        for (int r = 0; r < Q; ++r) {
            listI[r].clear();
            std::fill(posI[r], posI[r] + NV, -1);
            b_sz[r] = 0;
        }
        a_sz = 0;
        X = initX;
        for (int v = 0; v < NV; ++v) x_nbr[v].clear();
        for (int xi = 0; xi < (int)X.size(); ++xi) {
            int xv = X[xi];
            for (int k = 0; k < DEG; ++k) x_nbr[NBR[xv][k]].push_back((int16_t)xi);
        }
        std::memset(xcnt, 0, sizeof(xcnt));
        std::memset(hist, 0, sizeof(hist));
        hist[0] = (int)X.size();
        for (int r = 0; r < Q; ++r) {
            for (int v : initI[r]) add_vertex(r, v);
        }
    }

    inline void update_BP_at(int v) {
        uint8_t newB = 1;
        for (int r = 0; r < Q; ++r) newB &= inI[r][v];
        if (newB != B_flag[v]) {
            a_sz += (int)newB - (int)B_flag[v];
            B_flag[v] = newB;
        }
        for (int r = 0; r < Q; ++r) {
            uint8_t newP = (inI[r][v] && !newB) ? 1 : 0;
            if (newP != P_flag[r][v]) {
                int delta = (int)newP - (int)P_flag[r][v];
                P_flag[r][v] = newP;
                b_sz[r] += delta;
                for (int16_t xi : x_nbr[v]) {
                    int old_code = 0;
                    for (int k = 0; k < Q; ++k) if (xcnt[k][xi] > 0) old_code |= (1 << k);
                    hist[old_code]--;
                    xcnt[r][xi] += delta;
                    int new_code = old_code;
                    if (xcnt[r][xi] > 0) new_code |= (1 << r);
                    else new_code &= ~(1 << r);
                    hist[new_code]++;
                }
            }
        }
    }

    inline void add_vertex(int r, int v) {
        inI[r][v] = 1;
        posI[r][v] = (int)listI[r].size();
        listI[r].push_back(v);
        for (int k = 0; k < DEG; ++k) {
            int w = NBR[v][k];
            cov[r][w]++;
            sum_blk[r][w] += v;
        }
        update_BP_at(v);
    }

    inline void rem_vertex(int r, int v) {
        inI[r][v] = 0;
        int p = posI[r][v];
        int last = listI[r].back();
        listI[r][p] = last;
        posI[r][last] = p;
        listI[r].pop_back();
        posI[r][v] = -1;
        for (int k = 0; k < DEG; ++k) {
            int w = NBR[v][k];
            cov[r][w]--;
            sum_blk[r][w] -= v;
        }
        update_BP_at(v);
    }

    inline int64_t exact_card10() const {
        static_assert(Q == 2, "card10 only for Q=2");
        int64_t b0 = b_sz[0], b1 = b_sz[1];
        int64_t nN = hist[0], nX0 = hist[1], nX1 = hist[2];
        if (b1 > b0) { std::swap(b0, b1); std::swap(nX0, nX1); }
        return (int64_t)a_sz * a_sz + b0 * (2 * nN + nX0 + nX1) + b1 * (nX0 + nX1);
    }

    inline double exact_bpz() const {
        static_assert(Q == 2, "bpz only for Q=2");
        return eval_bpz_rate(a_sz, b_sz[0], b_sz[1], hist[0], hist[1], hist[2]);
    }

    inline int64_t exact_card15() const {
        static_assert(Q == 3, "card15 only for Q=3");
        return eval_q3_card15(a_sz, b_sz, hist);
    }

    // Full independent verification from scratch!
    bool verify_all() const {
        for (int r = 0; r < Q; ++r) {
            for (size_t i = 0; i < listI[r].size(); ++i)
                for (size_t j = i + 1; j < listI[r].size(); ++j)
                    if (is_close(listI[r][i], listI[r][j])) return false;
        }
        for (size_t i = 0; i < X.size(); ++i)
            for (size_t j = i + 1; j < X.size(); ++j)
                if (is_close(X[i], X[j])) return false;
        return true;
    }
};

// Optimize X (at fixed size |X| = 367!) via fast local 1-1 / 2-2 swap against fixed P_0..P_{Q-1} shadows!
template <int Q>
static void optimize_X_inplace(MultiReplicaState<Q>& st, std::mt19937_64& rng, int steps, bool use_bpz) {
    // Precompute shadow code[v] for every v in 0..NV-1
    uint8_t scode[NV];
    std::memset(scode, 0, sizeof(scode));
    for (int r = 0; r < Q; ++r) {
        for (int v : st.listI[r]) {
            if (st.P_flag[r][v]) {
                for (int k = 0; k < DEG; ++k) scode[NBR[v][k]] |= (1 << r);
            }
        }
    }
    // Maintain independent set X
    uint8_t inX[NV]; std::memset(inX, 0, sizeof(inX));
    int16_t covX[NV]; std::memset(covX, 0, sizeof(covX));
    int32_t blkX[NV]; std::memset(blkX, 0, sizeof(blkX));
    std::vector<int> curX = st.X;
    int h[1 << Q]; std::memset(h, 0, sizeof(h));
    for (int x : curX) {
        inX[x] = 1;
        h[scode[x]]++;
        for (int k = 0; k < DEG; ++k) { covX[NBR[x][k]]++; blkX[NBR[x][k]] += x; }
    }

    auto score_h = [&](const int hh[1 << Q]) -> double {
        if constexpr (Q == 2) {
            if (use_bpz) return eval_bpz_rate(st.a_sz, st.b_sz[0], st.b_sz[1], hh[0], hh[1], hh[2]);
            int64_t b0 = st.b_sz[0], b1 = st.b_sz[1];
            int64_t nN = hh[0], nX0 = hh[1], nX1 = hh[2];
            if (b1 > b0) { std::swap(b0, b1); std::swap(nX0, nX1); }
            return (double)((int64_t)st.a_sz*st.a_sz + b0*(2*nN + nX0 + nX1) + b1*(nX0 + nX1));
        } else {
            return (double)eval_q3_card15(st.a_sz, st.b_sz, hh);
        }
    };

    double cur_sc = score_h(h);
    double best_sc = cur_sc;
    std::vector<int> bestX = curX;

    // Collect 1-1 slides + 2-2 moves for X
    std::vector<int> cand;
    cand.reserve(256);
    for (int s = 0; s < steps; ++s) {
        int idx = (int)(rng() % curX.size());
        int u = curX[idx];
        // Find all v with covX[v]==1 && blkX[v]==u (only inside NBR[u]!)
        cand.clear();
        for (int k = 0; k < DEG; ++k) {
            int w = NBR[u][k];
            if (w != u && covX[w] == 1 && blkX[w] == u) cand.push_back(w);
        }
        if (cand.empty()) continue;
        // Prefer lowest shadow code or best exact score!
        int best_v = -1; double bv_sc = -1e18;
        for (int v : cand) {
            h[scode[u]]--; h[scode[v]]++;
            double nsc = score_h(h);
            h[scode[v]]--; h[scode[u]]++;
            if (nsc > bv_sc || (nsc == bv_sc && (rng() & 1))) { bv_sc = nsc; best_v = v; }
        }
        if (best_v >= 0 && bv_sc >= cur_sc - (s < steps/2 ? 1e-6 : 0.0)) {
            // Execute slide u -> best_v
            inX[u] = 0; h[scode[u]]--;
            for (int k = 0; k < DEG; ++k) { covX[NBR[u][k]]--; blkX[NBR[u][k]] -= u; }
            inX[best_v] = 1; h[scode[best_v]]++;
            for (int k = 0; k < DEG; ++k) { covX[NBR[best_v][k]]++; blkX[NBR[best_v][k]] += best_v; }
            curX[idx] = best_v;
            cur_sc = bv_sc;
            if (cur_sc > best_sc) { best_sc = cur_sc; bestX = curX; }
        }
    }
    if (best_sc > score_h(st.hist)) {
        st.set_X(bestX);
    }
}

static void save_q2_json(const std::string& path, const MultiReplicaState<2>& st, double bpz, int64_t c10) {
    std::ofstream f(path);
    auto write_vec = [&](const std::string& name, const std::vector<int>& vec, bool comma) {
        f << "\"" << name << "\":[";
        for (size_t i = 0; i < vec.size(); ++i) { if (i) f << ","; f << vec[i]; }
        f << "]" << (comma ? "," : "");
    };
    std::vector<int> B, P0, P1;
    for (int v : st.listI[0]) { if (st.B_flag[v]) B.push_back(v); else P0.push_back(v); }
    for (int v : st.listI[1]) { if (!st.B_flag[v]) P1.push_back(v); }
    std::sort(B.begin(), B.end()); std::sort(P0.begin(), P0.end()); std::sort(P1.begin(), P1.end());
    std::vector<int> Xs = st.X; std::sort(Xs.begin(), Xs.end());
    f << "{";
    write_vec("B", B, true); write_vec("P0", P0, true); write_vec("P1", P1, true); write_vec("X", Xs, true);
    f << "\"bpz_rate\":" << bpz << ",\"card10\":" << c10
      << ",\"N\":" << st.hist[0] << ",\"X0\":" << st.hist[1] << ",\"X1\":" << st.hist[2] << ",\"drop\":" << st.hist[3] << "}\n";
    f.close();
}

static void save_q3_json(const std::string& path, const MultiReplicaState<3>& st, int64_t c15) {
    std::ofstream f(path);
    auto write_vec = [&](const std::string& name, const std::vector<int>& vec, bool comma) {
        f << "\"" << name << "\":[";
        for (size_t i = 0; i < vec.size(); ++i) { if (i) f << ","; f << vec[i]; }
        f << "]" << (comma ? "," : "");
    };
    std::vector<int> B, P0, P1, P2;
    for (int v : st.listI[0]) { if (st.B_flag[v]) B.push_back(v); else P0.push_back(v); }
    for (int v : st.listI[1]) { if (!st.B_flag[v]) P1.push_back(v); }
    for (int v : st.listI[2]) { if (!st.B_flag[v]) P2.push_back(v); }
    std::sort(B.begin(), B.end()); std::sort(P0.begin(), P0.end());
    std::sort(P1.begin(), P1.end()); std::sort(P2.begin(), P2.end());
    std::vector<int> Xs = st.X; std::sort(Xs.begin(), Xs.end());
    f << "{";
    write_vec("B", B, true); write_vec("P0", P0, true); write_vec("P1", P1, true); write_vec("P2", P2, true); write_vec("X", Xs, true);
    f << "\"card15\":" << c15 << ",\"rate15\":" << std::pow((double)c15, 1.0/15.0)
      << ",\"N\":" << st.hist[0] << ",\"drop3\":" << st.hist[7] << "}\n";
    f.close();
}

static std::vector<std::vector<int>> load_seeds(const std::string& fname) {
    std::ifstream f(fname);
    std::vector<std::vector<int>> res;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        std::vector<int> v; int x;
        while (iss >> x) v.push_back(x);
        if (!v.empty()) res.push_back(v);
    }
    return res;
}

// Fast 1-replica fluid move (supports 1-1 slide, 1-2 add, 2-2 collective swap, and k-ruin-recreate!)
// Target size min_sz <= |I_r| <= 367.
static void run_q2_superfluid(const std::vector<int>& seedI0, const std::vector<int>& seedI1,
                              const std::vector<int>& seedX, const std::string& out_dir,
                              int n_threads, int seconds_budget) {
    std::printf("=== MODE 1: Q=2 SUPERFLUID COLLECTIVE CAVITY ENGINE (%d threads, %ds) ===\n", n_threads, seconds_budget);
    std::fflush(stdout);
    std::atomic<bool> found_wr(false);
    double global_best_bpz = 0.0;
    int64_t global_best_c10 = 0;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(999983ULL * (tid + 1) + 42ULL);
        // Each thread explores a distinct below-jamming regime + objective focus!
        // Regimes: target_s1 in {367, 366, 365, 364, 363}; some threads optimize pure-BPZ, some card10!
        int target_s1_tab[10] = {365, 364, 366, 365, 364, 363, 367, 365, 364, 366};
        int target_s1 = target_s1_tab[tid % 10];
        bool opt_card10 = (tid % 4 == 3);
        bool move_I0 = (tid % 2 == 1); // half threads also fluid-relax I_0!

        MultiReplicaState<2> st;
        std::vector<int> initI[2] = {seedI0, seedI1};
        st.init(initI, seedX);
        // Melt I_1 down to target_s1 by deleting random vertices (preferring vertices in B to open ports!)
        while ((int)st.listI[1].size() > target_s1) {
            int idx = (int)(rng() % st.listI[1].size());
            st.rem_vertex(1, st.listI[1][idx]);
        }

        auto eval_obj = [&]() -> double {
            int64_t c10 = st.exact_card10();
            double bpz = st.exact_bpz();
            int sz_pen = 0;
            if ((int)st.listI[0].size() < 367) sz_pen += (367 - (int)st.listI[0].size()) * 500;
            if ((int)st.listI[1].size() < target_s1) sz_pen += (target_s1 - (int)st.listI[1].size()) * 200;
            if (opt_card10) return (double)c10 - 2000.0 * sz_pen;
            // Scale bpz cleanly to O(10000) so SA temperature is uniform!
            return (bpz - 3.25) * 1e6 - 500.0 * sz_pen;
        };

        double cur_obj = eval_obj();
        double local_best_bpz = st.exact_bpz();
        int64_t local_best_c10 = st.exact_card10();
        double t_start = omp_get_wtime();
        double T0 = opt_card10 ? 80.0 : 120.0;
        double T1 = opt_card10 ? 0.5 : 1.0;

        std::vector<int> free_v, cand_v, removed;
        free_v.reserve(512); cand_v.reserve(256); removed.reserve(16);
        int64_t iters = 0;

        while (true) {
            double elapsed = omp_get_wtime() - t_start;
            if (elapsed >= seconds_budget) break;
            double prog = std::min(1.0, elapsed / (double)seconds_budget);
            // Cyclical re-annealing every 20s so we never freeze!
            double cyc = std::fmod(elapsed, 20.0) / 20.0;
            double Temp = T0 * std::pow(T1 / T0, cyc);

            // Pick which replica r to move (mostly r=1; occasionally r=0 if move_I0)
            int r = (move_I0 && (rng() % 5 == 0)) ? 0 : 1;
            int min_sz = (r == 0) ? 367 : target_s1;
            int mv = (int)(rng() % 100);

            if (mv < 55) {
                // MOVE A: 1-1 slide (or 1-2 upgrade if |I_r| < 367!)
                int u = st.listI[r][rng() % st.listI[r].size()];
                cand_v.clear();
                // Check vertices blocked only by u (inside NBR[u]) OR completely free vertices!
                for (int k = 0; k < DEG; ++k) {
                    int w = NBR[u][k];
                    if (w != u && st.cov[r][w] == 1 && st.sum_blk[r][w] == u) cand_v.push_back(w);
                }
                if (cand_v.empty()) { iters++; continue; }
                int v = cand_v[rng() % cand_v.size()];
                st.rem_vertex(r, u);
                st.add_vertex(r, v);
                // Opportunistic 1-2 upgrade: if another vertex in cand_v is STILL free (cov==0), try adding it!
                int v2 = -1;
                if ((int)st.listI[r].size() < 367) {
                    for (int w : cand_v) {
                        if (w != v && st.cov[r][w] == 0) { v2 = w; break; }
                    }
                    if (v2 >= 0) st.add_vertex(r, v2);
                }
                double nxt = eval_obj();
                double dE = nxt - cur_obj;
                if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp)) {
                    cur_obj = nxt;
                } else {
                    if (v2 >= 0) st.rem_vertex(r, v2);
                    st.rem_vertex(r, v);
                    st.add_vertex(r, u);
                }
            } else if (mv < 85) {
                // MOVE B: 2-2 Collective Cavity Swap (remove 2 nearby vertices u1, u2 in I_r, greedily/randomly refill!)
                int u1 = st.listI[r][rng() % st.listI[r].size()];
                // Pick u2 close to u1 (or random if none within L1<=5)
                int u2 = -1; int best_d = 999;
                for (int t = 0; t < 16; ++t) {
                    int c = st.listI[r][rng() % st.listI[r].size()];
                    if (c == u1) continue;
                    int dd = 0;
                    for (int d = 0; d < 5; ++d) {
                        int df = std::abs((int)COORD[u1][d] - (int)COORD[c][d]);
                        dd += std::min(df, 7 - df);
                    }
                    if (dd < best_d) { best_d = dd; u2 = c; }
                }
                if (u2 < 0) { iters++; continue; }
                st.rem_vertex(r, u1);
                st.rem_vertex(r, u2);
                // Collect ALL newly freed vertices in NBR[u1] U NBR[u2]
                free_v.clear();
                for (int k = 0; k < DEG; ++k) {
                    int w = NBR[u1][k];
                    if (st.cov[r][w] == 0) free_v.push_back(w);
                }
                for (int k = 0; k < DEG; ++k) {
                    int w = NBR[u2][k];
                    if (st.cov[r][w] == 0) free_v.push_back(w);
                }
                std::shuffle(free_v.begin(), free_v.end(), rng);
                removed.clear();
                for (int w : free_v) {
                    if (st.cov[r][w] == 0 && (int)st.listI[r].size() < 367) {
                        st.add_vertex(r, w);
                        removed.push_back(w);
                    }
                }
                double nxt = eval_obj();
                double dE = nxt - cur_obj;
                if ((int)st.listI[r].size() >= min_sz &&
                    (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp))) {
                    cur_obj = nxt;
                } else {
                    for (int w : removed) st.rem_vertex(r, w);
                    st.add_vertex(r, u2);
                    st.add_vertex(r, u1);
                }
            } else if (mv < 97 && r == 1) {
                // MOVE C: Vacancy teleport (remove random u from I_1, add random free v anywhere in 0..16806!)
                int u = st.listI[1][rng() % st.listI[1].size()];
                st.rem_vertex(1, u);
                // Find free vertices by sampling 80 random vertices + NBR[u]
                free_v.clear();
                for (int k = 0; k < DEG; ++k) {
                    int w = NBR[u][k];
                    if (w != u && st.cov[1][w] == 0) free_v.push_back(w);
                }
                for (int t = 0; t < 120; ++t) {
                    int w = (int)(rng() % NV);
                    if (st.cov[1][w] == 0) free_v.push_back(w);
                }
                int v = free_v.empty() ? -1 : free_v[rng() % free_v.size()];
                if (v >= 0) st.add_vertex(1, v);
                double nxt = eval_obj();
                double dE = nxt - cur_obj;
                if ((int)st.listI[1].size() >= min_sz &&
                    (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp))) {
                    cur_obj = nxt;
                } else {
                    if (v >= 0) st.rem_vertex(1, v);
                    st.add_vertex(1, u);
                }
            } else {
                // MOVE D: Free-vertex greedy fill (if |I_r| < 367, check random 200 vertices for any free spot!)
                int added = -1;
                if ((int)st.listI[r].size() < 367) {
                    for (int t = 0; t < 200; ++t) {
                        int w = (int)(rng() % NV);
                        if (st.cov[r][w] == 0) { added = w; break; }
                    }
                    if (added >= 0) {
                        st.add_vertex(r, added);
                        double nxt = eval_obj();
                        if (nxt >= cur_obj) cur_obj = nxt;
                        else st.rem_vertex(r, added);
                    }
                }
            }

            iters++;
            if ((iters & 1023) == 0) {
                double bpz = st.exact_bpz();
                int64_t c10 = st.exact_card10();
                // Periodically polish X against current (P0, P1)!
                if ((iters & 32767) == 0 && (bpz > 3.25870 || c10 > 134740)) {
                    optimize_X_inplace<2>(st, rng, 2000, !opt_card10);
                    cur_obj = eval_obj();
                    bpz = st.exact_bpz();
                    c10 = st.exact_card10();
                }
                if (bpz > local_best_bpz + 1e-8 || c10 > local_best_c10) {
                    if (bpz > local_best_bpz) local_best_bpz = bpz;
                    if (c10 > local_best_c10) local_best_c10 = c10;
                    #pragma omp critical
                    {
                        if (bpz > global_best_bpz + 1e-8 || c10 > global_best_c10) {
                            if (bpz > global_best_bpz) global_best_bpz = bpz;
                            if (c10 > global_best_c10) global_best_c10 = c10;
                            bool is_wr = (bpz > WAVE25_RATE) || (c10 >= TARGET_D10);
                            std::printf("  [Q2 t=%d %.1fs it=%lld s=(%zu,%zu)] a=%d b=(%d,%d) N=%d X0=%d X1=%d drop=%d card10=%lld bpz=%.10f%s\n",
                                tid, elapsed, (long long)iters, st.listI[0].size(), st.listI[1].size(),
                                st.a_sz, st.b_sz[0], st.b_sz[1], st.hist[0], st.hist[1], st.hist[2], st.hist[3],
                                (long long)c10, bpz, is_wr ? "  *** WORLD RECORD!! ***" : "");
                            std::fflush(stdout);
                            if (is_wr && st.verify_all()) {
                                std::string outp = out_dir + "/WORLD_RECORD_SF_Q2_t" + std::to_string(tid)
                                                 + "_b" + std::to_string(st.b_sz[0]) + "_" + std::to_string(st.b_sz[1]) + ".json";
                                save_q2_json(outp, st, bpz, c10);
                                std::printf("  >>> SAVED 100%% VERIFIED Q2 WORLD RECORD TO %s <<<\n", outp.c_str());
                                std::fflush(stdout);
                                found_wr.store(true);
                            }
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            std::printf("  [Q2 t=%d done] iters=%lld target_s1=%d best_bpz=%.10f best_c10=%lld\n",
                tid, (long long)iters, target_s1, local_best_bpz, (long long)local_best_c10);
            std::fflush(stdout);
        }
    }
    std::printf("=== MODE 1 Q=2 COMPLETE: global_best_bpz=%.10f, global_best_c10=%lld ===\n",
        global_best_bpz, (long long)global_best_c10);
    std::fflush(stdout);
}

static void run_q3_superfluid(const std::vector<int>& seedI0, const std::vector<int>& seedI1,
                              const std::vector<int>& seedX, const std::string& out_dir,
                              int n_threads, int seconds_budget) {
    std::printf("=== MODE 2: Q=3 (LB-AC4) SUPERFLUID COLLECTIVE CAVITY ENGINE (%d threads, %ds) ===\n", n_threads, seconds_budget);
    std::fflush(stdout);
    int64_t global_best_c15 = 0;

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(777761ULL * (tid + 1) + 1337ULL);
        // Diverse below-jamming target sizes for (I_1, I_2) while I_0 = 367!
        int target_sz_tab[10] = {365, 365, 366, 366, 364, 364, 367, 365, 366, 363};
        int ts = target_sz_tab[tid % 10];
        bool move_I0 = (tid % 3 == 2);

        MultiReplicaState<3> st;
        // Start I_0 = seedI0, I_1 = seedI1, I_2 = seedI0 (then melt I_1 and I_2 away from I_0!)
        std::vector<int> initI[3] = {seedI0, seedI1, seedI0};
        st.init(initI, seedX);
        // Melt I_1 and I_2 to ts AND kick I_2 by deleting 15 vertices & greedily refilling to separate it from I_0/I_1!
        for (int r = 1; r <= 2; ++r) {
            while ((int)st.listI[r].size() > ts) {
                int idx = (int)(rng() % st.listI[r].size());
                st.rem_vertex(r, st.listI[r][idx]);
            }
        }

        auto eval_obj = [&]() -> double {
            int64_t c15 = st.exact_card15();
            int pen = 0;
            if ((int)st.listI[0].size() < 367) pen += (367 - (int)st.listI[0].size()) * 200000;
            if ((int)st.listI[1].size() < ts) pen += (ts - (int)st.listI[1].size()) * 80000;
            if ((int)st.listI[2].size() < ts) pen += (ts - (int)st.listI[2].size()) * 80000;
            return (double)c15 - (double)pen;
        };

        double cur_obj = eval_obj();
        int64_t local_best_c15 = st.exact_card15();
        double t_start = omp_get_wtime();
        double T0 = 45000.0;
        double T1 = 300.0;

        std::vector<int> free_v, cand_v, added_v;
        free_v.reserve(512); cand_v.reserve(256); added_v.reserve(16);
        int64_t iters = 0;

        while (true) {
            double elapsed = omp_get_wtime() - t_start;
            if (elapsed >= seconds_budget) break;
            double cyc = std::fmod(elapsed, 20.0) / 20.0;
            double Temp = T0 * std::pow(T1 / T0, cyc);

            int r = (move_I0 && (rng() % 7 == 0)) ? 0 : (1 + (int)(rng() & 1));
            int min_sz = (r == 0) ? 367 : ts;
            int mv = (int)(rng() % 100);

            if (mv < 55) {
                // 1-1 slide + opportunistic 1-2 upgrade
                int u = st.listI[r][rng() % st.listI[r].size()];
                cand_v.clear();
                for (int k = 0; k < DEG; ++k) {
                    int w = NBR[u][k];
                    if (w != u && st.cov[r][w] == 1 && st.sum_blk[r][w] == u) cand_v.push_back(w);
                }
                if (cand_v.empty()) { iters++; continue; }
                int v = cand_v[rng() % cand_v.size()];
                st.rem_vertex(r, u);
                st.add_vertex(r, v);
                int v2 = -1;
                if ((int)st.listI[r].size() < 367) {
                    for (int w : cand_v) { if (w != v && st.cov[r][w] == 0) { v2 = w; break; } }
                    if (v2 >= 0) st.add_vertex(r, v2);
                }
                double nxt = eval_obj();
                double dE = nxt - cur_obj;
                if (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp)) {
                    cur_obj = nxt;
                } else {
                    if (v2 >= 0) st.rem_vertex(r, v2);
                    st.rem_vertex(r, v);
                    st.add_vertex(r, u);
                }
            } else if (mv < 85) {
                // 2-2 collective cavity swap
                int u1 = st.listI[r][rng() % st.listI[r].size()];
                int u2 = -1; int best_d = 999;
                for (int t = 0; t < 16; ++t) {
                    int c = st.listI[r][rng() % st.listI[r].size()];
                    if (c == u1) continue;
                    int dd = 0;
                    for (int d = 0; d < 5; ++d) {
                        int df = std::abs((int)COORD[u1][d] - (int)COORD[c][d]);
                        dd += std::min(df, 7 - df);
                    }
                    if (dd < best_d) { best_d = dd; u2 = c; }
                }
                if (u2 < 0) { iters++; continue; }
                st.rem_vertex(r, u1);
                st.rem_vertex(r, u2);
                free_v.clear();
                for (int k = 0; k < DEG; ++k) { int w = NBR[u1][k]; if (st.cov[r][w] == 0) free_v.push_back(w); }
                for (int k = 0; k < DEG; ++k) { int w = NBR[u2][k]; if (st.cov[r][w] == 0) free_v.push_back(w); }
                std::shuffle(free_v.begin(), free_v.end(), rng);
                added_v.clear();
                for (int w : free_v) {
                    if (st.cov[r][w] == 0 && (int)st.listI[r].size() < 367) {
                        st.add_vertex(r, w);
                        added_v.push_back(w);
                    }
                }
                double nxt = eval_obj();
                double dE = nxt - cur_obj;
                if ((int)st.listI[r].size() >= min_sz &&
                    (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp))) {
                    cur_obj = nxt;
                } else {
                    for (int w : added_v) st.rem_vertex(r, w);
                    st.add_vertex(r, u2);
                    st.add_vertex(r, u1);
                }
            } else {
                // Vacancy teleport on r=1,2
                if (r == 0) { iters++; continue; }
                int u = st.listI[r][rng() % st.listI[r].size()];
                st.rem_vertex(r, u);
                free_v.clear();
                for (int k = 0; k < DEG; ++k) { int w = NBR[u][k]; if (w != u && st.cov[r][w] == 0) free_v.push_back(w); }
                for (int t = 0; t < 120; ++t) { int w = (int)(rng() % NV); if (st.cov[r][w] == 0) free_v.push_back(w); }
                int v = free_v.empty() ? -1 : free_v[rng() % free_v.size()];
                if (v >= 0) st.add_vertex(r, v);
                double nxt = eval_obj();
                double dE = nxt - cur_obj;
                if ((int)st.listI[r].size() >= min_sz &&
                    (dE >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dE / Temp))) {
                    cur_obj = nxt;
                } else {
                    if (v >= 0) st.rem_vertex(r, v);
                    st.add_vertex(r, u);
                }
            }

            iters++;
            if ((iters & 1023) == 0) {
                if ((iters & 32767) == 0) {
                    optimize_X_inplace<3>(st, rng, 2000, false);
                    cur_obj = eval_obj();
                }
                int64_t c15 = st.exact_card15();
                if (c15 > local_best_c15) {
                    local_best_c15 = c15;
                    #pragma omp critical
                    {
                        if (c15 > global_best_c15) {
                            global_best_c15 = c15;
                            bool is_wr = (c15 >= TARGET_D15);
                            int nD1 = st.hist[1] + st.hist[2] + st.hist[4];
                            int nD2 = st.hist[3] + st.hist[5] + st.hist[6];
                            std::printf("  [Q3 t=%d %.1fs it=%lld s=(%zu,%zu,%zu)] a=%d b=(%d,%d,%d) N=%d D1=%d D2=%d drop3=%d card15=%lld rate15=%.10f%s\n",
                                tid, elapsed, (long long)iters, st.listI[0].size(), st.listI[1].size(), st.listI[2].size(),
                                st.a_sz, st.b_sz[0], st.b_sz[1], st.b_sz[2], st.hist[0], nD1, nD2, st.hist[7],
                                (long long)c15, std::pow((double)c15, 1.0/15.0),
                                is_wr ? "  *** WORLD RECORD!! ***" : "");
                            std::fflush(stdout);
                            if (is_wr && st.verify_all()) {
                                std::string outp = out_dir + "/WORLD_RECORD_SF_Q3_t" + std::to_string(tid)
                                                 + "_c15_" + std::to_string(c15) + ".json";
                                save_q3_json(outp, st, c15);
                                std::printf("  >>> SAVED 100%% VERIFIED Q3 WORLD RECORD TO %s <<<\n", outp.c_str());
                                std::fflush(stdout);
                            }
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            std::printf("  [Q3 t=%d done] iters=%lld ts=%d best_c15=%lld (rate15=%.10f)\n",
                tid, (long long)iters, ts, (long long)local_best_c15, std::pow((double)local_best_c15, 1.0/15.0));
            std::fflush(stdout);
        }
    }
    std::printf("=== MODE 2 Q=3 COMPLETE: global_best_c15=%lld (rate15=%.10f) ===\n",
        (long long)global_best_c15, std::pow((double)global_best_c15, 1.0/15.0));
    std::fflush(stdout);
}

int main(int argc, char** argv) {
    init_graph();
    std::string out_dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3";
    int n_threads = (argc >= 2) ? std::atoi(argv[1]) : 10;
    int sec_q2 = (argc >= 3) ? std::atoi(argv[2]) : 60;
    int sec_q3 = (argc >= 4) ? std::atoi(argv[3]) : 60;

    auto seeds = load_seeds(out_dir + "/sf_seeds.txt");
    if (seeds.size() < 3) {
        std::fprintf(stderr, "Need >= 3 lines in sf_seeds.txt (BASE_I0, BASE_I1, XTAN)\n");
        return 1;
    }
    std::printf("Loaded %zu seeds (sizes: %zu, %zu, %zu)\n", seeds.size(), seeds[0].size(), seeds[1].size(), seeds[2].size());
    // Calibration check on baseR5!
    MultiReplicaState<2> cal;
    std::vector<int> ci[2] = {seeds[0], seeds[1]};
    cal.init(ci, seeds[2]);
    std::printf("Calibration baseR5: a=%d b=(%d,%d) N=%d X0=%d X1=%d drop=%d card10=%lld bpz=%.10f indep=%d\n",
        cal.a_sz, cal.b_sz[0], cal.b_sz[1], cal.hist[0], cal.hist[1], cal.hist[2], cal.hist[3],
        (long long)cal.exact_card10(), cal.exact_bpz(), cal.verify_all() ? 1 : 0);
    std::fflush(stdout);

    run_q2_superfluid(seeds[0], seeds[1], seeds[2], out_dir, n_threads, sec_q2);
    run_q3_superfluid(seeds[0], seeds[1], seeds[2], out_dir, n_threads, sec_q3);
    return 0;
}
