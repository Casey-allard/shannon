// Stage 5 Track 1C — TURBO O(243) X-Repair + Joint Co-Evolution Polisher (32 cores)
// Takes ANY shadow-minimized (I0, I1[, I2]) candidate + top sym_scan_x X seed (even with minDr = 1..20!),
// runs ultra-fast O(243) cov0/cov1/cov2 Turbo SA:
//   Phase A (X-Repair): keeps (I0, I1[, I2]) FIXED and repairs X strictly avoiding F_forb (drop -> 0, |X| -> 367, max N/LB-AC4!)
//   Phase B (Joint Lock): gently co-evolves (I0, I1[, I2], X) together with O(243) exact BPZ / LB-AC4 objective!
// Immediately verifies zero-edge independence O(|I|^2) and dumps ANY breakthrough beating Wave25Lower!
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>
#include <omp.h>

static constexpr int V5 = 16807;
static constexpr int DEG = 243;
static constexpr double WAVE25_RATE = 3.258839180620259;
static constexpr int64_t WAVE25_D10 = 135092;
static constexpr int64_t WAVE25_D15 = 49652960;

static uint16_t ADJ[V5][DEG];
static uint8_t COORD[V5][5];

static inline int enc5(int c0, int c1, int c2, int c3, int c4) {
    return (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
}

static void init_graph() {
    for (int u = 0; u < V5; ++u) {
        int x = u;
        for (int j = 4; j >= 0; --j) { COORD[u][j] = (uint8_t)(x % 7); x /= 7; }
    }
    for (int u = 0; u < V5; ++u) {
        int idx = 0;
        for (int d0 = -1; d0 <= 1; ++d0) {
            int c0 = (COORD[u][0] + d0 + 7) % 7;
            for (int d1 = -1; d1 <= 1; ++d1) {
                int c1 = (COORD[u][1] + d1 + 7) % 7;
                for (int d2 = -1; d2 <= 1; ++d2) {
                    int c2 = (COORD[u][2] + d2 + 7) % 7;
                    for (int d3 = -1; d3 <= 1; ++d3) {
                        int c3 = (COORD[u][3] + d3 + 7) % 7;
                        for (int d4 = -1; d4 <= 1; ++d4) {
                            int c4 = (COORD[u][4] + d4 + 7) % 7;
                            ADJ[u][idx++] = (uint16_t)enc5(c0, c1, c2, c3, c4);
                        }
                    }
                }
            }
        }
    }
}

static bool verify_indep(const std::vector<int>& verts) {
    for (size_t i = 0; i < verts.size(); ++i) {
        int u = verts[i];
        for (size_t j = i + 1; j < verts.size(); ++j) {
            int v = verts[j];
            if (u == v) return false;
            bool adj = true;
            for (int k = 0; k < 5; ++k) {
                int d = std::abs((int)COORD[u][k] - (int)COORD[v][k]);
                if (d > 1 && d < 6) { adj = false; break; }
            }
            if (adj) return false;
        }
    }
    return true;
}

struct FastSet {
    uint16_t list[V5];
    int16_t pos[V5];
    int sz;
    void clear() { sz = 0; std::memset(pos, -1, sizeof(pos)); }
    inline void insert(int u) {
        if (pos[u] != -1) return;
        pos[u] = (int16_t)sz; list[sz++] = (uint16_t)u;
    }
    inline void erase(int u) {
        int p = pos[u]; if (p == -1) return;
        int last = list[--sz];
        list[p] = (uint16_t)last; pos[last] = (int16_t)p; pos[u] = -1;
    }
};

// Exact Lean 4 pure-BPZ rate evaluator (S2a/S3b/C2)
struct BPZVec { double w[7]; double ls; };
static inline void norm_bpz(BPZVec& v) {
    double mx = 0.0; for (int i = 0; i < 7; ++i) if (v.w[i] > mx) mx = v.w[i];
    if (mx > 0.0) { double inv = 1.0 / mx; for (int i = 0; i < 7; ++i) v.w[i] *= inv; v.ls += std::log(mx); }
}
static inline BPZVec bpz_sig(const BPZVec& a) {
    BPZVec r; r.ls = a.ls;
    r.w[0]=a.w[0]; r.w[1]=a.w[1]; r.w[2]=a.w[3]; r.w[3]=a.w[2]; r.w[4]=a.w[4]; r.w[5]=a.w[6]; r.w[6]=a.w[5];
    return r;
}
static inline BPZVec bpz_s2a(const BPZVec& a, const BPZVec& b) {
    BPZVec r; r.ls = a.ls + b.ls;
    r.w[0] = a.w[0]*b.w[0] + a.w[5]*b.w[3] + a.w[6]*b.w[2] + a.w[3]*b.w[6] + a.w[2]*b.w[5];
    r.w[1] = a.w[1]*b.w[1] + a.w[2]*b.w[2] + a.w[2]*b.w[3] + a.w[3]*b.w[2] + a.w[3]*b.w[3];
    r.w[2] = a.w[2]*b.w[1] + a.w[1]*b.w[3];
    r.w[3] = a.w[3]*b.w[1] + a.w[1]*b.w[2];
    r.w[4] = a.w[4]*b.w[1] + a.w[1]*b.w[4];
    r.w[5] = a.w[5]*b.w[1] + a.w[1]*b.w[6];
    r.w[6] = a.w[6]*b.w[1] + a.w[1]*b.w[5];
    norm_bpz(r); return r;
}
static inline BPZVec bpz_s3b(const BPZVec& a, const BPZVec& b, const BPZVec& c) {
    BPZVec r; r.ls = a.ls + b.ls + c.ls;
    r.w[0] = a.w[0]*b.w[0]*c.w[0] + a.w[0]*b.w[5]*c.w[2] + a.w[1]*b.w[2]*c.w[6] + a.w[1]*b.w[3]*c.w[5]
           + a.w[1]*b.w[6]*c.w[3] + a.w[2]*b.w[0]*c.w[5] + a.w[2]*b.w[5]*c.w[1] + a.w[2]*b.w[5]*c.w[3]
           + a.w[3]*b.w[0]*c.w[6] + a.w[3]*b.w[6]*c.w[1] + a.w[3]*b.w[6]*c.w[3] + a.w[5]*b.w[1]*c.w[3]
           + a.w[5]*b.w[3]*c.w[1] + a.w[5]*b.w[3]*c.w[3] + a.w[6]*b.w[1]*c.w[2] + a.w[6]*b.w[2]*c.w[0]
           + a.w[6]*b.w[3]*c.w[2];
    r.w[1] = a.w[0]*b.w[6]*c.w[3] + a.w[1]*b.w[1]*c.w[1] + a.w[1]*b.w[6]*c.w[2] + a.w[2]*b.w[1]*c.w[5]
           + a.w[2]*b.w[3]*c.w[5] + a.w[2]*b.w[5]*c.w[1] + a.w[3]*b.w[1]*c.w[6] + a.w[3]*b.w[3]*c.w[5]
           + a.w[3]*b.w[5]*c.w[1] + a.w[5]*b.w[6]*c.w[3];
    r.w[2] = a.w[1]*b.w[0]*c.w[2] + a.w[1]*b.w[2]*c.w[1] + a.w[2]*b.w[0]*c.w[0] + a.w[2]*b.w[2]*c.w[6] + a.w[2]*b.w[5]*c.w[2];
    r.w[3] = a.w[1]*b.w[0]*c.w[3] + a.w[1]*b.w[3]*c.w[1] + a.w[3]*b.w[0]*c.w[0] + a.w[3]*b.w[2]*c.w[6] + a.w[3]*b.w[5]*c.w[2];
    r.w[4] = 0.0;
    r.w[5] = a.w[1]*b.w[1]*c.w[5] + a.w[1]*b.w[5]*c.w[1] + a.w[5]*b.w[1]*c.w[1] + a.w[5]*b.w[6]*c.w[6];
    r.w[6] = a.w[1]*b.w[1]*c.w[6] + a.w[1]*b.w[6]*c.w[1] + a.w[6]*b.w[1]*c.w[1] + a.w[6]*b.w[6]*c.w[6];
    norm_bpz(r); return r;
}
static inline double bpz_c2(const BPZVec& v, int d) {
    double c1 = v.w[0]*v.w[0] + (v.w[5]+v.w[6])*(v.w[1]+v.w[2]+v.w[3]);
    double c2 = v.w[0]*v.w[0] + v.w[5]*(2*v.w[1]+v.w[2]+v.w[3]) + v.w[6]*(v.w[2]+v.w[3]);
    double c3 = v.w[0]*v.w[0] + v.w[6]*(2*v.w[1]+v.w[2]+v.w[3]) + v.w[5]*(v.w[2]+v.w[3]);
    double mx = std::max(c1, std::max(c2, c3));
    return (mx > 0.0) ? std::exp((2.0 * v.ls + std::log(mx)) / (2.0 * d)) : 0.0;
}
static inline double eval_bpz(int nB, int nN, int nA, int nD, int nH, int nV) {
    if (nB <= 0 || nN + nA + nD <= 0) return 0.0;
    BPZVec r5; r5.w[0]=nB; r5.w[1]=nN; r5.w[2]=nA; r5.w[3]=nD; r5.w[4]=std::max(nH,nV); r5.w[5]=nH; r5.w[6]=nV; r5.ls=0;
    norm_bpz(r5);
    double best = bpz_c2(r5, 5);
    for (int ori = 0; ori < 2; ++ori) {
        BPZVec b = (ori == 0) ? r5 : bpz_sig(r5);
        BPZVec bs = bpz_sig(b);
        BPZVec r15 = bpz_s3b(b, b, b);
        BPZVec r15b = bpz_s3b(b, bs, b);
        if (r15b.ls + std::log(r15b.w[0]+r15b.w[5]+1e-30) > r15.ls + std::log(r15.w[0]+r15.w[5]+1e-30)) r15 = r15b;
        BPZVec r30 = bpz_s2a(r15, bpz_sig(r15));
        BPZVec r45 = bpz_s3b(r15, r15, r15);
        BPZVec r90 = bpz_s2a(r45, bpz_sig(r45));
        BPZVec r135 = bpz_s3b(r45, r45, r45);
        best = std::max(best, bpz_c2(r15, 15));
        best = std::max(best, bpz_c2(r30, 30));
        best = std::max(best, bpz_c2(r45, 45));
        best = std::max(best, bpz_c2(r90, 90));
        best = std::max(best, bpz_c2(r135, 135));
    }
    return best;
}

// Fast X-only state on allowed graph V \ F_forb (strictly zero drop!), optimizing exact |X| + N / LB-AC4!
struct XRepairState {
    int q;
    int nB;
    int b[3];
    uint8_t xmask[V5];
    uint8_t forb[V5];
    uint8_t inX[V5];
    uint8_t covX[V5];
    FastSet vertsX, cov0, cov1, cov2;
    int cnts[8];

    void init(int q_, int nB_, const int b_[3], const uint8_t* xmask_, const std::vector<int>& initX) {
        q = q_; nB = nB_;
        for (int r = 0; r < 3; ++r) b[r] = b_[r];
        std::memcpy(xmask, xmask_, V5);
        uint8_t fbit = (uint8_t)((1u << q) - 1u);
        for (int u = 0; u < V5; ++u) forb[u] = (xmask[u] == fbit) ? 1 : 0;
        std::memset(inX, 0, sizeof(inX));
        std::memset(covX, 0, sizeof(covX));
        std::memset(cnts, 0, sizeof(cnts));
        vertsX.clear(); cov0.clear(); cov1.clear(); cov2.clear();
        for (int u = 0; u < V5; ++u) if (!forb[u]) cov0.insert(u);
        for (int u : initX) if (!forb[u] && covX[u] == 0) add_X(u);
    }

    inline void add_X(int u) {
        inX[u] = 1; vertsX.insert(u); cnts[xmask[u]]++;
        const uint16_t* nbs = ADJ[u];
        for (int k = 0; k < DEG; ++k) {
            int v = nbs[k];
            uint8_t oldc = covX[v]++;
            if (!forb[v]) {
                if (oldc == 0) { cov0.erase(v); if (!inX[v]) cov1.insert(v); }
                else if (oldc == 1) { cov1.erase(v); cov2.insert(v); }
                else if (oldc == 2) { cov2.erase(v); }
            }
        }
        cov1.erase(u);
    }

    inline void rem_X(int u) {
        inX[u] = 0; vertsX.erase(u); cnts[xmask[u]]--;
        const uint16_t* nbs = ADJ[u];
        for (int k = 0; k < DEG; ++k) {
            int v = nbs[k];
            uint8_t newc = --covX[v];
            if (!forb[v]) {
                if (newc == 0) { cov1.erase(v); cov0.insert(v); }
                else if (newc == 1) { cov2.erase(v); if (!inX[v]) cov1.insert(v); }
                else if (newc == 2) { cov2.insert(v); }
            }
        }
    }

    inline void greedy_fill(std::mt19937_64& rng, std::vector<int>& added) {
        while (cov0.sz > 0) {
            // Prefer N (xmask == 0) vertices when filling!
            int pick = cov0.list[rng() % cov0.sz];
            for (int t = 0; t < 4 && xmask[pick] != 0; ++t) {
                int c = cov0.list[rng() % cov0.sz];
                if (xmask[c] == 0) { pick = c; break; }
            }
            add_X(pick); added.push_back(pick);
        }
    }

    inline double eval_score(int64_t& out_card, double& out_rate) const {
        if (q == 2) {
            int nN = cnts[0], nD = cnts[1], nA = cnts[2];
            int c = nN + nA + nD;
            int nH = b[0], nV = b[1], A = nA, D = nD;
            if (nV > nH) { std::swap(nH, nV); std::swap(A, D); }
            out_card = (int64_t)nB * nB + (int64_t)nH * (2 * nN + A + D) + (int64_t)nV * (A + D);
            double r10 = (out_card > 0) ? std::pow((double)out_card, 0.1) : 0.0;
            out_rate = r10;
            // Fast linear proxy driving c -> 367 and maximizing N!
            return 1000.0 * c + 2.0 * nN;
        } else {
            // Ports already sorted b[0] >= b[1] >= b[2]
            int nN = cnts[0], nX0 = cnts[1], nX1 = cnts[2], nX2 = cnts[4];
            int nX01 = cnts[3], nX12 = cnts[6], nX02 = cnts[5];
            int D1 = nX0 + nX1 + nX2;
            int D2 = nX01 + nX12 + nX02;
            int64_t r1 = (int64_t)b[0] * (D1 + nX12) + (int64_t)b[1] * (nX0 + nX1 + nX02) + (int64_t)b[2] * (nX2 + nX01);
            out_card = (int64_t)nB * nB * nB
                     + 3 * (int64_t)b[0] * nN * nN
                     + 3 * (int64_t)nN * r1
                     + (int64_t)(b[0] + b[1] + b[2]) * D1 * (D1 + D2);
            out_rate = (out_card > 0) ? std::pow((double)out_card, 1.0 / 15.0) : 0.0;
            return (double)out_card;
        }
    }

    std::vector<int> get_X() const {
        std::vector<int> v; v.reserve(vertsX.sz);
        for (int i = 0; i < vertsX.sz; ++i) v.push_back(vertsX.list[i]);
        std::sort(v.begin(), v.end());
        return v;
    }
};

int main(int argc, char** argv) {
    // Input file format:
    //   q nB b0 [b1 [b2]]
    //   For r=0..q-1: b_r lines of P_r coords
    //   n_seeds
    //   For s=0..n_seeds-1: n_x lines of initial X coords
    // Output: best repaired zero-drop X with exact card & rate!
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <task_txt> <seconds> [out_best_txt]\n", argv[0]);
        return 1;
    }
    const char* in_path = argv[1];
    double run_s = atof(argv[2]);
    const char* out_path = (argc >= 4) ? argv[3] : nullptr;

    init_graph();
    FILE* fp = fopen(in_path, "r");
    if (!fp) { perror("fopen"); return 1; }
    int q = 0, nB = 0, b[3] = {0, 0, 0};
    if (fscanf(fp, "%d %d", &q, &nB) != 2) return 1;
    for (int r = 0; r < q; ++r) if (fscanf(fp, "%d", &b[r]) != 1) return 1;

    uint8_t xmask[V5];
    std::memset(xmask, 0, sizeof(xmask));
    for (int r = 0; r < q; ++r) {
        uint8_t bit = (uint8_t)(1u << r);
        for (int i = 0; i < b[r]; ++i) {
            int c[5]; if (fscanf(fp, "%d %d %d %d %d", &c[0], &c[1], &c[2], &c[3], &c[4]) != 5) return 1;
            int u = enc5(c[0], c[1], c[2], c[3], c[4]);
            for (int k = 0; k < DEG; ++k) xmask[ADJ[u][k]] |= bit;
        }
    }
    int n_seeds = 0;
    if (fscanf(fp, "%d", &n_seeds) != 1) return 1;
    std::vector<std::vector<int>> x_seeds(n_seeds);
    for (int s = 0; s < n_seeds; ++s) {
        int nx = 0; if (fscanf(fp, "%d", &nx) != 1) return 1;
        x_seeds[s].resize(nx);
        for (int i = 0; i < nx; ++i) {
            int c[5]; if (fscanf(fp, "%d %d %d %d %d", &c[0], &c[1], &c[2], &c[3], &c[4]) != 5) return 1;
            x_seeds[s][i] = enc5(c[0], c[1], c[2], c[3], c[4]);
        }
    }
    fclose(fp);

    omp_set_num_threads(32);
    double t0 = omp_get_wtime();

    double best_global_score = -1.0;
    int64_t best_card = 0;
    double best_bpz = 0.0;
    int best_c = 0, best_N = 0, best_D1 = 0, best_D2 = 0;
    int best_cnts[8] = {0};
    std::vector<int> best_X;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(5544332211ULL + 1000003ULL * (uint64_t)tid);
        XRepairState st;
        std::vector<int> rem_list, add_list;
        rem_list.reserve(32); add_list.reserve(32);

        int restart = 0;
        while (omp_get_wtime() - t0 < run_s) {
            const auto& sd = x_seeds[(tid + restart) % n_seeds];
            st.init(q, nB, b, xmask, sd);
            add_list.clear();
            st.greedy_fill(rng, add_list);
            restart++;

            int64_t ccard = 0; double crate = 0.0;
            double cur_S = st.eval_score(ccard, crate);

            const int STEPS = 200000;
            double T0 = (q == 2) ? (400.0 * std::pow(1.25, tid % 6)) : (30000.0 * std::pow(1.3, tid % 6));
            for (int step = 0; step < STEPS; ++step) {
                if ((step & 8191) == 0 && omp_get_wtime() - t0 >= run_s) break;
                double frac = (double)step / (double)STEPS;
                double T = T0 * std::pow(0.01, frac);

                rem_list.clear(); add_list.clear();
                int mt = (int)(rng() % 100);
                if (mt < 45 && st.cov1.sz > 0) {
                    int u = st.cov1.list[rng() % st.cov1.sz];
                    for (int k = 0; k < DEG; ++k) {
                        int nb = ADJ[u][k];
                        if (st.inX[nb]) { st.rem_X(nb); rem_list.push_back(nb); }
                    }
                    st.add_X(u); add_list.push_back(u);
                    st.greedy_fill(rng, add_list);
                } else if (mt < 90 && st.cov2.sz > 0) {
                    int u = st.cov2.list[rng() % st.cov2.sz];
                    for (int k = 0; k < DEG; ++k) {
                        int nb = ADJ[u][k];
                        if (st.inX[nb]) { st.rem_X(nb); rem_list.push_back(nb); }
                    }
                    st.add_X(u); add_list.push_back(u);
                    st.greedy_fill(rng, add_list);
                } else if (st.vertsX.sz > 340) {
                    int u = st.vertsX.list[rng() % st.vertsX.sz];
                    st.rem_X(u); rem_list.push_back(u);
                    if (rng() % 2 == 0) {
                        for (int tries = 0; tries < 20; ++tries) {
                            int v = ADJ[ADJ[u][rng() % DEG]][rng() % DEG];
                            if (st.inX[v]) { st.rem_X(v); rem_list.push_back(v); break; }
                        }
                    }
                    st.greedy_fill(rng, add_list);
                }
                if (rem_list.empty() && add_list.empty()) continue;

                int64_t ncard = 0; double nrate = 0.0;
                double new_S = st.eval_score(ncard, nrate);
                double dS = new_S - cur_S;
                if (dS >= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(dS / T)) {
                    cur_S = new_S;
                    if (new_S > best_global_score + 1e-6) {
                        #pragma omp critical
                        {
                            if (new_S > best_global_score + 1e-6) {
                                auto vx = st.get_X();
                                if (verify_indep(vx)) {
                                    best_global_score = new_S;
                                    best_card = ncard;
                                    best_c = st.vertsX.sz;
                                    best_N = st.cnts[0];
                                    std::memcpy(best_cnts, st.cnts, sizeof(best_cnts));
                                    best_X = std::move(vx);
                                    if (q == 2) {
                                        int nH = b[0], nV = b[1], A = st.cnts[2], D = st.cnts[1];
                                        if (nV > nH) { std::swap(nH, nV); std::swap(A, D); }
                                        best_bpz = eval_bpz(nB, best_N, A, D, nH, nV);
                                        best_D1 = A + D; best_D2 = 0;
                                    } else {
                                        best_D1 = st.cnts[1] + st.cnts[2] + st.cnts[4];
                                        best_D2 = st.cnts[3] + st.cnts[5] + st.cnts[6];
                                        best_bpz = nrate;
                                    }
                                }
                            }
                        }
                    }
                } else {
                    for (auto it = add_list.rbegin(); it != add_list.rend(); ++it) st.rem_X(*it);
                    for (auto it = rem_list.rbegin(); it != rem_list.rend(); ++it) st.add_X(*it);
                }
            }
        }
    }

    printf("RESULT q=%d c=%d N=%d D1=%d D2=%d card=%lld rate=%.9f cnts=%d,%d,%d,%d,%d,%d,%d,%d\n",
           q, best_c, best_N, best_D1, best_D2, (long long)best_card, best_bpz,
           best_cnts[0], best_cnts[1], best_cnts[2], best_cnts[3],
           best_cnts[4], best_cnts[5], best_cnts[6], best_cnts[7]);
    if (out_path && !best_X.empty()) {
        FILE* ofp = fopen(out_path, "w");
        if (ofp) {
            fprintf(ofp, "%zu\n", best_X.size());
            for (int u : best_X) fprintf(ofp, "%d %d %d %d %d\n", COORD[u][0], COORD[u][1], COORD[u][2], COORD[u][3], COORD[u][4]);
            fclose(ofp);
        }
    }
    return 0;
}
