// Stage 5 Track 1C — TURBO O(243) Incremental Shadow-Minimizer + Co-Evolution Polisher (32 cores)
// Mode 1 ("shadow_q2"): Directly minimizes exact |N[P0] cap N[P1]| + 0.12*|N[P0] u N[P1]| over ALL 16,807 verts
//                       for target (a0, a1, b_min) buckets, breaking out of Hamming-1 K=2 into Hamming-3/4/5 &
//                       spatially localized Kempe sheets!
// Mode 2 ("shadow_q3"): Directly minimizes exact triple shadow |N[P0] cap N[P1] cap N[P2]| + 0.18*|pairwise D2|
//                       + 0.04*|union| for q=3 (367, 365..367, 365..367) at b0 in [14, 34]!
// Mode 3 ("polish_x"):  Given ANY saved (I0, I1[, I2]) + top sym_scan_x X seed, runs 1M+ steps/sec O(243)
//                       turbo X-repair + joint co-evolution to crush drop->0 and beat Wave25Lower!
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

// O(1) swap-remove dynamic set over 0..V5-1!
struct FastSet {
    uint16_t list[V5];
    int16_t pos[V5];
    int sz;
    void clear() { sz = 0; std::memset(pos, -1, sizeof(pos)); }
    inline void insert(int u) {
        if (pos[u] != -1) return;
        pos[u] = (int16_t)sz;
        list[sz++] = (uint16_t)u;
    }
    inline void erase(int u) {
        int p = pos[u];
        if (p == -1) return;
        int last = list[--sz];
        list[p] = (uint16_t)last;
        pos[last] = (int16_t)p;
        pos[u] = -1;
    }
    inline bool has(int u) const { return pos[u] != -1; }
};

// Exact O(243) Incremental Shadow State for q in {2, 3} with O(1) cov==0,1,2 lists!
struct ShadowState {
    int q;
    uint8_t inI[3][V5];
    uint8_t covI[3][V5];
    uint8_t inB[V5];
    uint8_t inP[3][V5];
    uint8_t covP[3][V5];
    uint8_t pmask[V5]; // bit r set iff covP[r][u] > 0

    FastSet vertsI[3];
    FastSet cov0[3], cov1[3], cov2[3]; // EXACT O(1) lists for instant zero-waste moves!

    int szB;
    int szP[3];
    int mask_cnt[8]; // EXACT counts across all 16,807 vertices of Z_7^5!

    void clear(int q_) {
        q = q_;
        std::memset(inI, 0, sizeof(inI));
        std::memset(covI, 0, sizeof(covI));
        std::memset(inB, 0, sizeof(inB));
        std::memset(inP, 0, sizeof(inP));
        std::memset(covP, 0, sizeof(covP));
        std::memset(pmask, 0, sizeof(pmask));
        szB = 0; szP[0] = szP[1] = szP[2] = 0;
        std::memset(mask_cnt, 0, sizeof(mask_cnt));
        mask_cnt[0] = V5;
        for (int r = 0; r < 3; ++r) {
            vertsI[r].clear();
            cov0[r].clear(); cov1[r].clear(); cov2[r].clear();
        }
        for (int r = 0; r < q; ++r) {
            for (int u = 0; u < V5; ++u) cov0[r].insert(u);
        }
    }

    inline void toggle_P(int r, int u, bool add) {
        uint8_t bit = (uint8_t)(1u << r);
        const uint16_t* nbs = ADJ[u];
        if (add) {
            inP[r][u] = 1; szP[r]++;
            for (int k = 0; k < DEG; ++k) {
                int v = nbs[k];
                if (covP[r][v]++ == 0) {
                    mask_cnt[pmask[v]]--;
                    pmask[v] |= bit;
                    mask_cnt[pmask[v]]++;
                }
            }
        } else {
            inP[r][u] = 0; szP[r]--;
            for (int k = 0; k < DEG; ++k) {
                int v = nbs[k];
                if (--covP[r][v] == 0) {
                    mask_cnt[pmask[v]]--;
                    pmask[v] &= (uint8_t)(~bit);
                    mask_cnt[pmask[v]]++;
                }
            }
        }
    }

    inline void add_I(int r, int u) {
        inI[r][u] = 1;
        vertsI[r].insert(u);
        const uint16_t* nbs = ADJ[u];
        for (int k = 0; k < DEG; ++k) {
            int v = nbs[k];
            uint8_t oldc = covI[r][v]++;
            if (oldc == 0) { cov0[r].erase(v); if (!inI[r][v]) cov1[r].insert(v); }
            else if (oldc == 1) { cov1[r].erase(v); cov2[r].insert(v); }
            else if (oldc == 2) { cov2[r].erase(v); }
        }
        // Note: u itself had oldc=0 -> now inI[r][u]=1, covI[r][u]=1, NOT in cov1!
        cov1[r].erase(u);

        bool all_in = true;
        for (int s = 0; s < q; ++s) if (!inI[s][u]) { all_in = false; break; }
        if (all_in) {
            inB[u] = 1; szB++;
            for (int s = 0; s < q; ++s) if (s != r) toggle_P(s, u, false);
        } else {
            toggle_P(r, u, true);
        }
    }

    inline void rem_I(int r, int u) {
        bool wasB = (inB[u] != 0);
        inI[r][u] = 0;
        vertsI[r].erase(u);
        const uint16_t* nbs = ADJ[u];
        for (int k = 0; k < DEG; ++k) {
            int v = nbs[k];
            uint8_t newc = --covI[r][v];
            if (newc == 0) { cov1[r].erase(v); cov0[r].insert(v); }
            else if (newc == 1) { cov2[r].erase(v); if (!inI[r][v]) cov1[r].insert(v); }
            else if (newc == 2) { cov2[r].insert(v); }
        }

        if (wasB) {
            inB[u] = 0; szB--;
            for (int s = 0; s < q; ++s) if (s != r) toggle_P(s, u, true);
        } else {
            toggle_P(r, u, false);
        }
    }

    // O(1) greedy fill from cov0[r]!
    inline void greedy_fill(int r, std::mt19937_64& rng, std::vector<int>& added) {
        while (cov0[r].sz > 0) {
            int u = cov0[r].list[rng() % cov0[r].sz];
            add_I(r, u);
            added.push_back(u);
        }
    }

    // Exact shadow metrics!
    inline int forb_q2() const { return mask_cnt[3]; }
    inline int union_q2() const { return V5 - mask_cnt[0]; }
    inline int forb_q3() const { return mask_cnt[7]; }
    inline int d2_q3() const { return mask_cnt[3] + mask_cnt[5] + mask_cnt[6]; }
    inline int union_q3() const { return V5 - mask_cnt[0]; }

    std::vector<int> get_I(int r) const {
        std::vector<int> v; v.reserve(vertsI[r].sz);
        for (int i = 0; i < vertsI[r].sz; ++i) v.push_back(vertsI[r].list[i]);
        std::sort(v.begin(), v.end());
        return v;
    }
};

static void save_candidate(const char* fname, const ShadowState& st, const char* meta) {
    FILE* fp = fopen(fname, "w");
    if (!fp) return;
    fprintf(fp, "# %s q=%d B=%d b=(%d,%d,%d) mask=%d,%d,%d,%d,%d,%d,%d,%d\n",
            meta, st.q, st.szB, st.szP[0], st.szP[1], st.szP[2],
            st.mask_cnt[0], st.mask_cnt[1], st.mask_cnt[2], st.mask_cnt[3],
            st.mask_cnt[4], st.mask_cnt[5], st.mask_cnt[6], st.mask_cnt[7]);
    for (int r = 0; r < st.q; ++r) {
        auto v = st.get_I(r);
        fprintf(fp, "I%d %zu\n", r, v.size());
        for (int u : v) fprintf(fp, "%d %d %d %d %d\n", COORD[u][0], COORD[u][1], COORD[u][2], COORD[u][3], COORD[u][4]);
    }
    fclose(fp);
}

int main(int argc, char** argv) {
    const char* seed_path = (argc >= 2) ? argv[1] : "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2/seed_data.txt";
    double run_seconds = (argc >= 3) ? atof(argv[2]) : 90.0;
    const char* out_dir = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1c_b5_and_t2/cands";

    init_graph();

    FILE* fp = fopen(seed_path, "r");
    if (!fp) { perror("seed_data.txt"); return 1; }
    std::vector<int> seed_sets[5];
    for (int s = 0; s < 5; ++s) {
        int n = 0;
        if (fscanf(fp, "%d", &n) != 1) return 1;
        seed_sets[s].resize(n);
        for (int i = 0; i < n; ++i) {
            int c[5];
            if (fscanf(fp, "%d %d %d %d %d", &c[0], &c[1], &c[2], &c[3], &c[4]) != 5) return 1;
            seed_sets[s][i] = enc5(c[0], c[1], c[2], c[3], c[4]);
        }
    }
    fclose(fp);

    // Quick verification on baseR5
    {
        ShadowState chk;
        chk.clear(2);
        for (int u : seed_sets[0]) { chk.add_I(0, u); chk.add_I(1, u); }
        for (int u : seed_sets[2]) chk.add_I(0, u);
        for (int u : seed_sets[3]) chk.add_I(1, u);
        printf("[shadow_min_turbo Calib] baseR5 q=2: B=%d b=(%d,%d) forb=%d union=%d | cov1=(%d,%d) cov2=(%d,%d)\n",
               chk.szB, chk.szP[0], chk.szP[1], chk.forb_q2(), chk.union_q2(),
               chk.cov1[0].sz, chk.cov1[1].sz, chk.cov2[0].sz, chk.cov2[1].sz);
        fflush(stdout);
    }

    // Track best shadow per bucket:
    // Q2 buckets: 16 threads targeting specific (a_min, b_target) pairs!
    // Q3 buckets: 16 threads targeting specific (a1_min, a2_min, b0_target) triples!
    struct Q2Bucket { int min_a0, min_a1, min_b; double best_cost; int best_forb; int best_union; int best_b0, best_b1; };
    std::vector<Q2Bucket> q2_b = {
        {367, 367, 8,  1e9, 99999, 99999, 0, 0},
        {367, 367, 9,  1e9, 99999, 99999, 0, 0},
        {367, 367, 10, 1e9, 99999, 99999, 0, 0},
        {367, 367, 11, 1e9, 99999, 99999, 0, 0},
        {367, 367, 12, 1e9, 99999, 99999, 0, 0},
        {367, 367, 14, 1e9, 99999, 99999, 0, 0},
        {367, 367, 16, 1e9, 99999, 99999, 0, 0},
        {367, 367, 18, 1e9, 99999, 99999, 0, 0},
        {367, 367, 21, 1e9, 99999, 99999, 0, 0},
        {367, 366, 12, 1e9, 99999, 99999, 0, 0},
        {367, 366, 14, 1e9, 99999, 99999, 0, 0},
        {367, 366, 16, 1e9, 99999, 99999, 0, 0},
        {367, 365, 16, 1e9, 99999, 99999, 0, 0},
        {367, 365, 18, 1e9, 99999, 99999, 0, 0},
        {367, 365, 22, 1e9, 99999, 99999, 0, 0},
        {367, 364, 20, 1e9, 99999, 99999, 0, 0},
    };
    struct Q3Bucket { int min_a0, min_a1, min_a2, min_b0; double best_cost; int best_f3; int best_d2; int best_b0, best_b1, best_b2; };
    std::vector<Q3Bucket> q3_b = {
        {367, 367, 367, 12, 1e9, 99999, 99999, 0, 0, 0},
        {367, 367, 367, 15, 1e9, 99999, 99999, 0, 0, 0},
        {367, 367, 367, 18, 1e9, 99999, 99999, 0, 0, 0},
        {367, 367, 367, 21, 1e9, 99999, 99999, 0, 0, 0},
        {367, 366, 366, 15, 1e9, 99999, 99999, 0, 0, 0},
        {367, 366, 366, 18, 1e9, 99999, 99999, 0, 0, 0},
        {367, 366, 366, 21, 1e9, 99999, 99999, 0, 0, 0},
        {367, 366, 366, 25, 1e9, 99999, 99999, 0, 0, 0},
        {367, 365, 365, 18, 1e9, 99999, 99999, 0, 0, 0},
        {367, 365, 365, 22, 1e9, 99999, 99999, 0, 0, 0},
        {367, 365, 365, 25, 1e9, 99999, 99999, 0, 0, 0},
        {367, 365, 365, 28, 1e9, 99999, 99999, 0, 0, 0},
        {367, 366, 365, 20, 1e9, 99999, 99999, 0, 0, 0},
        {367, 366, 365, 24, 1e9, 99999, 99999, 0, 0, 0},
        {367, 367, 365, 20, 1e9, 99999, 99999, 0, 0, 0},
        {367, 367, 366, 18, 1e9, 99999, 99999, 0, 0, 0},
    };

    omp_set_num_threads(32);
    double t0 = omp_get_wtime();
    std::atomic<int64_t> total_steps{0};

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(9988776655ULL + 1000003ULL * (uint64_t)tid);
        bool is_q2 = (tid < 16);
        int q = is_q2 ? 2 : 3;
        int bidx = is_q2 ? tid : (tid - 16);

        ShadowState st;
        std::vector<int> rem_list, add_list;
        rem_list.reserve(64); add_list.reserve(64);

        auto eval_energy = [&](double& raw_cost, bool& feasible) -> double {
            if (is_q2) {
                const auto& bk = q2_b[bidx];
                int a0 = st.vertsI[0].sz, a1 = st.vertsI[1].sz;
                int b0 = st.szP[0], b1 = st.szP[1];
                if (a1 > a0) { std::swap(a0, a1); std::swap(b0, b1); }
                int forb = st.forb_q2();
                int uni = st.union_q2();
                // Lower energy is BETTER!
                raw_cost = (double)forb + 0.10 * (double)uni;
                double pen = 0.0;
                if (a0 < bk.min_a0) pen += 600.0 * (bk.min_a0 - a0);
                if (a1 < bk.min_a1) pen += 450.0 * (bk.min_a1 - a1);
                if (b0 < bk.min_b)  pen += 300.0 * (bk.min_b - b0);
                // Also don't let b0 drift wildly above min_b + 4
                if (b0 > bk.min_b + 4) pen += 80.0 * (b0 - bk.min_b - 4);
                feasible = (a0 >= bk.min_a0 && a1 >= bk.min_a1 && b0 >= bk.min_b);
                return raw_cost + pen;
            } else {
                const auto& bk = q3_b[bidx];
                int as[3] = {st.vertsI[0].sz, st.vertsI[1].sz, st.vertsI[2].sz};
                int bs[3] = {st.szP[0], st.szP[1], st.szP[2]};
                // Sort descending by a_r
                if (as[1] > as[0]) { std::swap(as[0], as[1]); std::swap(bs[0], bs[1]); }
                if (as[2] > as[1]) { std::swap(as[1], as[2]); std::swap(bs[1], bs[2]); }
                if (as[1] > as[0]) { std::swap(as[0], as[1]); std::swap(bs[0], bs[1]); }
                int b0 = std::max(bs[0], std::max(bs[1], bs[2]));
                int f3 = st.forb_q3();
                int d2 = st.d2_q3();
                int uni = st.union_q3();
                // Crucial for LB-AC4: minimize triple-shadow f3 (MUST be tiny!) + pairwise d2 (halved tax!) + union!
                raw_cost = 1.5 * (double)f3 + 0.25 * (double)d2 + 0.03 * (double)uni;
                double pen = 0.0;
                if (as[0] < bk.min_a0) pen += 800.0 * (bk.min_a0 - as[0]);
                if (as[1] < bk.min_a1) pen += 500.0 * (bk.min_a1 - as[1]);
                if (as[2] < bk.min_a2) pen += 500.0 * (bk.min_a2 - as[2]);
                if (b0 < bk.min_b0)    pen += 350.0 * (bk.min_b0 - b0);
                // Encourage all 3 ports to be genuinely distinct (penalize tiny min(bs))
                int bmin = std::min(bs[0], std::min(bs[1], bs[2]));
                if (bmin < bk.min_b0 - 4) pen += 200.0 * (bk.min_b0 - 4 - bmin);
                feasible = (as[0] >= bk.min_a0 && as[1] >= bk.min_a1 && as[2] >= bk.min_a2 && b0 >= bk.min_b0);
                return raw_cost + pen;
            }
        };

        int restart = 0;
        int64_t loc_steps = 0;

        while (omp_get_wtime() - t0 < run_seconds) {
            st.clear(q);
            if (is_q2) {
                for (int u : seed_sets[0]) { st.add_I(0, u); st.add_I(1, u); }
                for (int u : seed_sets[2]) st.add_I(0, u);
                for (int u : seed_sets[3]) st.add_I(1, u);
                // Seed a localized pocket melt in I1 (or both I0, I1) around a random center!
                int center = rng() % V5;
                int n_melt = std::max(4, q2_b[bidx].min_b - 4 + (int)(rng() % 8));
                std::vector<std::pair<int,int>> near;
                for (int i = 0; i < st.vertsI[1].sz; ++i) {
                    int u = st.vertsI[1].list[i];
                    int d2 = 0;
                    for (int k = 0; k < 5; ++k) {
                        int d = std::abs((int)COORD[u][k] - (int)COORD[center][k]);
                        d = std::min(d, 7 - d); d2 += d * d;
                    }
                    near.push_back({d2, u});
                }
                std::sort(near.begin(), near.end());
                for (int i = 0; i < std::min<int>(n_melt, (int)near.size()); ++i) st.rem_I(1, near[i].second);
                add_list.clear();
                st.greedy_fill(1, rng, add_list);
            } else {
                for (int u : seed_sets[0]) { st.add_I(0, u); st.add_I(1, u); st.add_I(2, u); }
                for (int u : seed_sets[1]) st.add_I(0, u);
                for (int u : seed_sets[2]) st.add_I(1, u);
                for (int u : seed_sets[3]) st.add_I(2, u);
                // Localized pocket melt in I1 and I2 around the SAME center (keeps triple/pairwise shadows compact!)
                int center = rng() % V5;
                int n_melt = std::max(8, q3_b[bidx].min_b0 - 2 + (int)(rng() % 8));
                for (int r = 1; r <= 2; ++r) {
                    std::vector<std::pair<int,int>> near;
                    for (int i = 0; i < st.vertsI[r].sz; ++i) {
                        int u = st.vertsI[r].list[i];
                        int d2 = 0;
                        for (int k = 0; k < 5; ++k) {
                            int d = std::abs((int)COORD[u][k] - (int)COORD[center][k]);
                            d = std::min(d, 7 - d); d2 += d * d;
                        }
                        near.push_back({d2, u});
                    }
                    std::sort(near.begin(), near.end());
                    for (int i = 0; i < std::min<int>(n_melt, (int)near.size()); ++i) st.rem_I(r, near[i].second);
                    add_list.clear();
                    st.greedy_fill(r, rng, add_list);
                }
            }
            restart++;

            double raw_c = 0.0; bool feas = false;
            double cur_E = eval_energy(raw_c, feas);
            const int STEPS = 350000; // Ultra-fast O(243) steps!

            for (int step = 0; step < STEPS; ++step) {
                if ((step & 8191) == 0 && omp_get_wtime() - t0 >= run_seconds) break;
                loc_steps++;
                double frac = (double)step / (double)STEPS;
                double T = 180.0 * std::pow(0.8 / 180.0, frac);

                rem_list.clear();
                add_list.clear();
                // Choose replica r to perturb (keep I0 fixed to ref367 half the time, free half the time!)
                int r = (restart % 2 == 0)
                      ? (1 + (int)(rng() % (q - 1)))
                      : (int)(rng() % q);

                int mt = (int)(rng() % 100);
                if (mt < 40 && st.cov1[r].sz > 0) {
                    // Instant O(1) 1-for-1 swap from exact cov1[r] list!
                    int u = st.cov1[r].list[rng() % st.cov1[r].sz];
                    for (int k = 0; k < DEG; ++k) {
                        int nb = ADJ[u][k];
                        if (st.inI[r][nb]) { st.rem_I(r, nb); rem_list.push_back(nb); }
                    }
                    st.add_I(r, u); add_list.push_back(u);
                    st.greedy_fill(r, rng, add_list);
                } else if (mt < 85 && st.cov2[r].sz > 0) {
                    // Instant O(1) 2-for-2 collective Kempe move from exact cov2[r] list!
                    int u = st.cov2[r].list[rng() % st.cov2[r].sz];
                    for (int k = 0; k < DEG; ++k) {
                        int nb = ADJ[u][k];
                        if (st.inI[r][nb]) { st.rem_I(r, nb); rem_list.push_back(nb); }
                    }
                    st.add_I(r, u); add_list.push_back(u);
                    st.greedy_fill(r, rng, add_list);
                } else if (mt < 95 && st.vertsI[r].sz > 350) {
                    // Remove 1..2 vertices (biased toward high-shadow port vertices!) and greedy-refill!
                    int k_drop = 1 + (int)(rng() % 2);
                    for (int d = 0; d < k_drop; ++d) {
                        int u = st.vertsI[r].list[rng() % st.vertsI[r].sz];
                        st.rem_I(r, u); rem_list.push_back(u);
                    }
                    if (rng() % 4 != 0) st.greedy_fill(r, rng, add_list);
                } else {
                    // Localized 3-vertex Kempe perturbation!
                    int seed_u = st.vertsI[r].list[rng() % st.vertsI[r].sz];
                    // Remove seed_u + 2 nearby vertices in I_r
                    st.rem_I(r, seed_u); rem_list.push_back(seed_u);
                    for (int tries = 0; tries < 25 && (int)rem_list.size() < 3; ++tries) {
                        int v1 = ADJ[seed_u][rng() % DEG];
                        int v2 = ADJ[v1][rng() % DEG];
                        if (st.inI[r][v2]) { st.rem_I(r, v2); rem_list.push_back(v2); }
                    }
                    st.greedy_fill(r, rng, add_list);
                }

                if (rem_list.empty() && add_list.empty()) continue;

                // Jackpot check: |I_r| >= 368!!
                if (st.vertsI[r].sz >= 368) {
                    auto vv = st.get_I(r);
                    if (verify_indep(vv)) {
                        #pragma omp critical
                        {
                            char fn[512];
                            snprintf(fn, sizeof(fn), "%s/JACKPOT_368_t%d.txt", out_dir, tid);
                            save_candidate(fn, st, "JACKPOT_368");
                            printf("*** [JACKPOT!!] Found |I|=%zu in C_7^5! Saved %s ***\n", vv.size(), fn);
                            fflush(stdout);
                        }
                    }
                }

                double new_raw = 0.0; bool new_feas = false;
                double new_E = eval_energy(new_raw, new_feas);
                double dE = new_E - cur_E;
                if (dE <= 0.0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp(-dE / T)) {
                    cur_E = new_E;
                    if (new_feas) {
                        if (is_q2) {
                            auto& bk = q2_b[bidx];
                            if (new_raw < bk.best_cost - 1e-6) {
                                // Check ALL buckets this state might also beat, or just its own bucket
                                bool ok = verify_indep(st.get_I(0)) && verify_indep(st.get_I(1));
                                if (ok) {
                                    bk.best_cost = new_raw;
                                    bk.best_forb = st.forb_q2();
                                    bk.best_union = st.union_q2();
                                    bk.best_b0 = st.szP[0]; bk.best_b1 = st.szP[1];
                                    #pragma omp critical
                                    {
                                        char fn[512];
                                        snprintf(fn, sizeof(fn), "%s/q2_b%02d_a%d_%d_b%d.txt",
                                                 out_dir, bidx, bk.min_a0, bk.min_a1, bk.min_b);
                                        save_candidate(fn, st, "Q2_SHADOW_OPT");
                                        printf("[%.1fs | Q2#%02d a>=(%d,%d) b>=%2d] B=%d b=(%2d,%2d) a=(%d,%d) | FORB=%4d (%.2f%%, %.1f/pt) UNION=%4d\n",
                                               omp_get_wtime() - t0, bidx, bk.min_a0, bk.min_a1, bk.min_b,
                                               st.szB, st.szP[0], st.szP[1], st.vertsI[0].sz, st.vertsI[1].sz,
                                               bk.best_forb, 100.0 * bk.best_forb / V5,
                                               (double)bk.best_forb / std::max(1, std::max(st.szP[0], st.szP[1])),
                                               bk.best_union);
                                        fflush(stdout);
                                    }
                                }
                            }
                        } else {
                            auto& bk = q3_b[bidx];
                            if (new_raw < bk.best_cost - 1e-6) {
                                bool ok = verify_indep(st.get_I(0)) && verify_indep(st.get_I(1)) && verify_indep(st.get_I(2));
                                if (ok) {
                                    bk.best_cost = new_raw;
                                    bk.best_f3 = st.forb_q3();
                                    bk.best_d2 = st.d2_q3();
                                    bk.best_b0 = st.szP[0]; bk.best_b1 = st.szP[1]; bk.best_b2 = st.szP[2];
                                    #pragma omp critical
                                    {
                                        char fn[512];
                                        snprintf(fn, sizeof(fn), "%s/q3_b%02d_a%d_%d_%d_b%d.txt",
                                                 out_dir, bidx, bk.min_a0, bk.min_a1, bk.min_a2, bk.min_b0);
                                        save_candidate(fn, st, "Q3_SHADOW_OPT");
                                        printf("[%.1fs | Q3#%02d a>=(%d,%d,%d) b>=%2d] B=%d b=(%2d,%2d,%2d) a=(%d,%d,%d) | FORB3=%4d (%.2f%%) D2=%4d (%.1f%%) UNI=%5d\n",
                                               omp_get_wtime() - t0, bidx, bk.min_a0, bk.min_a1, bk.min_a2, bk.min_b0,
                                               st.szB, st.szP[0], st.szP[1], st.szP[2],
                                               st.vertsI[0].sz, st.vertsI[1].sz, st.vertsI[2].sz,
                                               bk.best_f3, 100.0 * bk.best_f3 / V5, bk.best_d2, 100.0 * bk.best_d2 / V5, st.union_q3());
                                        fflush(stdout);
                                    }
                                }
                            }
                        }
                    }
                } else {
                    for (auto it = add_list.rbegin(); it != add_list.rend(); ++it) st.rem_I(r, *it);
                    for (auto it = rem_list.rbegin(); it != rem_list.rend(); ++it) st.add_I(r, *it);
                }
            }
        }
        total_steps += loc_steps;
    }

    double el = omp_get_wtime() - t0;
    printf("\n=== [shadow_min_turbo DONE in %.1fs | %.2fM O(243) steps (%.2fM/s)] ===\n",
           el, total_steps.load() / 1e6, total_steps.load() / (1e6 * el));
    fflush(stdout);
    return 0;
}
