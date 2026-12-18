// High-speed C++20/OpenMP Non-Decoupled 5D K5 Lattice Scanner
// Searches Families A1 (power-cyclic), A2 (negacyclic/cyclic/sparse 5x5 dual matrices via exact HNF),
// A3 (index-3 sublattices of high-r_min 3N lattices), and A4 (massive general cyclic + SA hill-climb)
// maximizing r_K5(Lambda, v) = min(d_inf(Lambda\{0}, 0), d_inf(Lambda, 2v), d_inf(Lambda, 3v))
// over ALL 16,807 discrete shifts v in Z_7^5 (restricted to weight >= 3, avoiding the provably
// obstructed wt<=2 shifts where alpha(G_v^5) <= alpha(C_7^4) <= 112).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

using std::array;
using std::string;
using std::vector;

static constexpr int D = 5;
static constexpr int P = 7;
static constexpr int V7 = 16807; // 7^5
static constexpr int POW7[5] = {2401, 343, 49, 7, 1};

struct ShiftInfo {
    int id_v;
    int id_2v;
    int id_3v;
    array<int, 5> v;
    int weight;
};

static vector<ShiftInfo> VALID_SHIFTS;

static inline int encode5(const array<int, 5>& x) {
    return x[0]*2401 + x[1]*343 + x[2]*49 + x[3]*7 + x[4];
}

static inline float torus_dist1(float a, float b) {
    float d = std::fabs(a - b);
    return (d > 3.5f) ? (7.0f - d) : d;
}

static inline float torus_dist1_zero(float a) {
    return (a > 3.5f) ? (7.0f - a) : a;
}

static void init_valid_shifts(bool trapfree_only) {
    VALID_SHIFTS.clear();
    for (int id = 1; id < V7; ++id) {
        int tmp = id;
        array<int, 5> v;
        int wt = 0;
        bool has_0_or_1 = false;
        for (int i = 4; i >= 0; --i) {
            v[i] = tmp % 7;
            tmp /= 7;
            if (v[i] != 0) ++wt;
            if (v[i] == 0 || v[i] == 1 || v[i] == 6) has_0_or_1 = true;
        }
        // Only canonical half up to -v: first nonzero in {1,2,3}
        int first_nz = 0;
        for (int i = 0; i < 5; ++i) {
            if (v[i] != 0) { first_nz = v[i]; break; }
        }
        if (first_nz > 3) continue;
        // Provable theorem: wt <= 2 => alpha(G_v^5) <= alpha(C_7^4) <= 112. Require wt >= 3!
        if (wt < 3) continue;
        if (trapfree_only && has_0_or_1) continue;
        array<int, 5> v2, v3;
        bool in2 = true, in3 = true;
        for (int i = 0; i < 5; ++i) {
            v2[i] = (2 * v[i]) % 7;
            v3[i] = (3 * v[i]) % 7;
            int c2 = (v2[i] > 3) ? (7 - v2[i]) : v2[i];
            int c3 = (v3[i] > 3) ? (7 - v3[i]) : v3[i];
            if (c2 > 1) in2 = false;
            if (c3 > 1) in3 = false;
        }
        if (in2 || in3) continue;
        VALID_SHIFTS.push_back({id, encode5(v2), encode5(v3), v, wt});
    }
}

struct Lattice {
    int N = 0;
    vector<array<float, 5>> pts;
    string family;
    string desc;
    // Optional integer representation
    bool is_cyclic = false;
    array<int, 5> gen = {0,0,0,0,0};
    array<array<int, 5>, 5> M = {}; // dual matrix if not cyclic
};

// Build cyclic lattice Lambda_N(a0, a1, a2, a3, a4)
static inline void build_cyclic_pts(int N, const array<int, 5>& a, vector<array<float, 5>>& pts) {
    pts.resize(N);
    float invN = 7.0f / static_cast<float>(N);
    for (int t = 0; t < N; ++t) {
        for (int i = 0; i < 5; ++i) {
            int r = (int)((1LL * t * a[i]) % N);
            if (r < 0) r += N;
            pts[t][i] = r * invN;
        }
    }
}

// Fast r_min for cyclic lattice (no need to allocate pts!)
static inline float cyclic_r_min(int N, const array<int, 5>& a) {
    float invN = 7.0f / static_cast<float>(N);
    float rmin = 7.0f;
    int half = N / 2;
    for (int t = 1; t <= half; ++t) {
        float d = 0.0f;
        for (int i = 0; i < 5; ++i) {
            int r = (int)((1LL * t * a[i]) % N);
            if (r > N - r) r = N - r;
            float di = r * invN;
            if (di > d) d = di;
        }
        if (d < rmin) {
            rmin = d;
            if (rmin < 1.50f) return rmin; // fast early exit
        }
    }
    return rmin;
}

// Exact integer Hermite Normal Form (upper triangular) of a 5x5 integer matrix M
// Finds unimodular U such that H = U * M is upper triangular with H[i][i] > 0.
// Returns det = prod H[i][i] (0 if singular or overflow).
static long long compute_hnf5(array<array<long long, 5>, 5> A, array<array<long long, 5>, 5>& H) {
    int r = 0;
    for (int c = 0; c < 5; ++c) {
        // Euclidean column reduction on rows r..4
        while (true) {
            int piv = -1;
            long long min_abs = 0;
            for (int i = r; i < 5; ++i) {
                long long val = std::llabs(A[i][c]);
                if (val > 0 && (piv == -1 || val < min_abs)) {
                    piv = i;
                    min_abs = val;
                }
            }
            if (piv == -1) return 0; // singular
            if (piv != r) std::swap(A[r], A[piv]);
            if (A[r][c] < 0) {
                for (int j = c; j < 5; ++j) A[r][j] = -A[r][j];
            }
            bool any_nz = false;
            for (int i = r + 1; i < 5; ++i) {
                if (A[i][c] != 0) {
                    long long q = A[i][c] / A[r][c];
                    for (int j = c; j < 5; ++j) {
                        A[i][j] -= q * A[r][j];
                        if (std::llabs(A[i][j]) > (1LL << 50)) return 0;
                    }
                    if (A[i][c] != 0) any_nz = true;
                }
            }
            if (!any_nz) break;
        }
        // Reduce entries above pivot
        for (int i = 0; i < r; ++i) {
            long long q = (A[i][c] >= 0) ? (A[i][c] / A[r][c]) : -((-A[i][c] + A[r][c] - 1) / A[r][c]);
            for (int j = c; j < 5; ++j) {
                A[i][j] -= q * A[r][j];
            }
        }
        ++r;
    }
    long long det = 1;
    for (int i = 0; i < 5; ++i) {
        if (A[i][i] <= 0 || det > 1000000LL / A[i][i]) return 0;
        det *= A[i][i];
    }
    H = A;
    return det;
}

// Enumerate all N = det(H) points x in [0, 7)^5 solving H * x = 7 * m (mod 7*Z^5), 0 <= m_i < H[i][i]
static bool build_hnf_pts(const array<array<long long, 5>, 5>& H, int N, vector<array<float, 5>>& pts) {
    pts.clear();
    pts.reserve(N);
    long long d0 = H[0][0], d1 = H[1][1], d2 = H[2][2], d3 = H[3][3], d4 = H[4][4];
    double x[5];
    for (long long m4 = 0; m4 < d4; ++m4) {
        x[4] = (7.0 * m4) / (double)d4;
        for (long long m3 = 0; m3 < d3; ++m3) {
            x[3] = (7.0 * m3 - H[3][4] * x[4]) / (double)d3;
            for (long long m2 = 0; m2 < d2; ++m2) {
                x[2] = (7.0 * m2 - H[2][3] * x[3] - H[2][4] * x[4]) / (double)d2;
                for (long long m1 = 0; m1 < d1; ++m1) {
                    x[1] = (7.0 * m1 - H[1][2] * x[2] - H[1][3] * x[3] - H[1][4] * x[4]) / (double)d1;
                    for (long long m0 = 0; m0 < d0; ++m0) {
                        x[0] = (7.0 * m0 - H[0][1] * x[1] - H[0][2] * x[2] - H[0][3] * x[3] - H[0][4] * x[4]) / (double)d0;
                        array<float, 5> pt;
                        for (int i = 0; i < 5; ++i) {
                            double v = std::fmod(x[i], 7.0);
                            if (v < 0.0) v += 7.0;
                            if (v >= 7.0) v -= 7.0;
                            pt[i] = static_cast<float>(v);
                        }
                        pts.push_back(pt);
                    }
                }
            }
        }
    }
    return (int)pts.size() == N;
}

static inline float pts_r_min(const vector<array<float, 5>>& pts) {
    // Since pts is a group (contains 0 at index 0), minimum pairwise distance equals min_{p != 0} ||p||_inf!
    float rmin = 7.0f;
    for (size_t k = 1; k < pts.size(); ++k) {
        float d = 0.0f;
        for (int i = 0; i < 5; ++i) {
            float di = torus_dist1_zero(pts[k][i]);
            if (di > d) d = di;
        }
        if (d < rmin) {
            rmin = d;
            if (rmin < 1.50f) return rmin;
        }
    }
    return rmin;
}

// Check if lattice is non-decoupled for shift v:
// Reject if any coordinate i with v[i] == 0 has <= 3 distinct residue values in pts.
static bool is_non_decoupled(const vector<array<float, 5>>& pts, const array<int, 5>& v) {
    for (int i = 0; i < 5; ++i) {
        if (v[i] != 0) continue;
        // Count distinct coordinates up to 1e-4
        vector<int> vals;
        vals.reserve(pts.size());
        for (const auto& p : pts) {
            vals.push_back((int)std::llround(p[i] * 10000.0f));
        }
        std::sort(vals.begin(), vals.end());
        vals.erase(std::unique(vals.begin(), vals.end()), vals.end());
        if (vals.size() <= 3) return false;
    }
    return true;
}

struct EvalResult {
    float r_min = 0.0f;
    float r_k5 = 0.0f;
    float d2v = 0.0f;
    float d3v = 0.0f;
    array<int, 5> best_v = {0,0,0,0,0};
    int best_k1_edges = 999999;
    int best_k1_greedy = 0;
    array<float, 5> best_phi = {0,0,0,0,0};
};

// Exact distance from lattice pts to integer vector w in Z_7^5
static inline float exact_dist_to_w(const vector<array<float, 5>>& pts, const array<int, 5>& w) {
    float best = 7.0f;
    for (const auto& p : pts) {
        float d = 0.0f;
        for (int i = 0; i < 5; ++i) {
            float di = torus_dist1(p[i], (float)w[i]);
            if (di > d) d = di;
        }
        if (d < best) best = d;
    }
    return best;
}

// Fast exact sweep over ALL 16,807 shifts using radius-2.0 distance painting into thread-local D[16807].
// Returns best r_k5 across all valid wt>=3 non-decoupled shifts.
static EvalResult evaluate_all_shifts(const vector<array<float, 5>>& pts, float rmin, float* Dbuf) {
    EvalResult res;
    res.r_min = rmin;
    const float CAP = 2.0f;
    std::fill(Dbuf, Dbuf + V7, CAP);

    int coords[5][4];
    float dists[5][4];
    int cnt[5];

    for (const auto& p : pts) {
        for (int i = 0; i < 5; ++i) {
            int f = (int)std::floor(p[i]);
            int c = 0;
            for (int off = -1; off <= 2; ++off) {
                int w = (f + off) % 7;
                if (w < 0) w += 7;
                float di = torus_dist1(p[i], (float)w);
                if (di < CAP) {
                    coords[i][c] = w;
                    dists[i][c] = di;
                    ++c;
                }
            }
            cnt[i] = c;
        }
        for (int i0 = 0; i0 < cnt[0]; ++i0) {
            int b0 = coords[0][i0] * 2401;
            float d0 = dists[0][i0];
            for (int i1 = 0; i1 < cnt[1]; ++i1) {
                int b1 = b0 + coords[1][i1] * 343;
                float d1 = std::max(d0, dists[1][i1]);
                for (int i2 = 0; i2 < cnt[2]; ++i2) {
                    int b2 = b1 + coords[2][i2] * 49;
                    float d2 = std::max(d1, dists[2][i2]);
                    for (int i3 = 0; i3 < cnt[3]; ++i3) {
                        int b3 = b2 + coords[3][i3] * 7;
                        float d3 = std::max(d2, dists[3][i3]);
                        for (int i4 = 0; i4 < cnt[4]; ++i4) {
                            int idx = b3 + coords[4][i4];
                            float d4 = std::max(d3, dists[4][i4]);
                            if (d4 < Dbuf[idx]) Dbuf[idx] = d4;
                        }
                    }
                }
            }
        }
    }

    // First pass: find max capped score across all VALID_SHIFTS
    float best_cap = -1.0f;
    int best_idx = -1;
    vector<int> tied_indices;
    for (int si = 0; si < (int)VALID_SHIFTS.size(); ++si) {
        const auto& s = VALID_SHIFTS[si];
        float sc = std::min(Dbuf[s.id_2v], Dbuf[s.id_3v]);
        if (sc > best_cap + 1e-6f) {
            best_cap = sc;
            best_idx = si;
            if (best_cap >= CAP - 1e-5f) {
                tied_indices.clear();
                tied_indices.push_back(si);
            }
        } else if (best_cap >= CAP - 1e-5f && sc >= CAP - 1e-5f) {
            tied_indices.push_back(si);
        }
    }

    if (best_idx < 0) return res;

    if (best_cap < CAP - 1e-5f) {
        // Check non-decoupled for best_idx; if decoupled, scan again skipping decoupled
        if (is_non_decoupled(pts, VALID_SHIFTS[best_idx].v)) {
            res.d2v = Dbuf[VALID_SHIFTS[best_idx].id_2v];
            res.d3v = Dbuf[VALID_SHIFTS[best_idx].id_3v];
            res.r_k5 = std::min(rmin, best_cap);
            res.best_v = VALID_SHIFTS[best_idx].v;
        } else {
            float b2 = -1.0f;
            int bi2 = -1;
            for (int si = 0; si < (int)VALID_SHIFTS.size(); ++si) {
                const auto& s = VALID_SHIFTS[si];
                float sc = std::min(Dbuf[s.id_2v], Dbuf[s.id_3v]);
                if (sc > b2 && is_non_decoupled(pts, s.v)) {
                    b2 = sc;
                    bi2 = si;
                }
            }
            if (bi2 >= 0) {
                res.d2v = Dbuf[VALID_SHIFTS[bi2].id_2v];
                res.d3v = Dbuf[VALID_SHIFTS[bi2].id_3v];
                res.r_k5 = std::min(rmin, b2);
                res.best_v = VALID_SHIFTS[bi2].v;
            }
        }
    } else {
        // Refine ALL tied >= 2.0 shifts with exact O(N) distance!
        float best_exact = -1.0f;
        for (int si : tied_indices) {
            const auto& s = VALID_SHIFTS[si];
            if (!is_non_decoupled(pts, s.v)) continue;
            array<int, 5> v2, v3;
            for (int i = 0; i < 5; ++i) {
                v2[i] = (2 * s.v[i]) % 7;
                v3[i] = (3 * s.v[i]) % 7;
            }
            float d2 = exact_dist_to_w(pts, v2);
            float d3 = exact_dist_to_w(pts, v3);
            float sc = std::min(d2, d3);
            if (sc > best_exact) {
                best_exact = sc;
                res.d2v = d2;
                res.d3v = d3;
                res.r_k5 = std::min(rmin, sc);
                res.best_v = s.v;
            }
        }
    }
    return res;
}

// Compute K=1 rounded G_v^(5) edges and greedy independent set size across multiple random phases
static void evaluate_k1_discrete(const vector<array<float, 5>>& pts, const array<int, 5>& v,
                                 EvalResult& res, uint64_t seed) {
    int N = (int)pts.size();
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<float> uni(0.0f, 1.0f);

    array<int, 5> shifts[5];
    int mults[5] = {0, 2, 5, 3, 4};
    for (int m = 0; m < 5; ++m) {
        for (int i = 0; i < 5; ++i) shifts[m][i] = (mults[m] * v[i]) % 7;
    }

    int best_edges = 999999;
    int best_greedy = 0;
    array<float, 5> best_phi = {0,0,0,0,0};

    vector<array<int, 5>> rpts(N);
    vector<vector<int>> adj(N);

    for (int trial = 0; trial < 24; ++trial) {
        array<float, 5> phi;
        if (trial == 0) phi = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        else if (trial == 1) phi = {0.5f, 0.5f, 0.5f, 0.5f, 0.5f};
        else {
            for (int i = 0; i < 5; ++i) phi[i] = uni(rng);
        }
        for (int k = 0; k < N; ++k) {
            for (int i = 0; i < 5; ++i) {
                int x = (int)std::floor(pts[k][i] + phi[i] + 0.5f) % 7;
                if (x < 0) x += 7;
                rpts[k][i] = x;
            }
            adj[k].clear();
        }
        int edges = 0;
        for (int a = 0; a < N; ++a) {
            for (int b = a + 1; b < N; ++b) {
                bool col = false;
                for (int m = 0; m < 5; ++m) {
                    bool in_box = true;
                    for (int i = 0; i < 5; ++i) {
                        int d = (rpts[a][i] - rpts[b][i] - shifts[m][i]) % 7;
                        if (d < 0) d += 7;
                        if (d > 1 && d < 6) { in_box = false; break; }
                    }
                    if (in_box) { col = true; break; }
                }
                if (col) {
                    adj[a].push_back(b);
                    adj[b].push_back(a);
                    ++edges;
                }
            }
        }
        // Min-degree greedy IS on K=1 conflict graph
        vector<int> deg(N);
        vector<char> alive(N, 1);
        for (int k = 0; k < N; ++k) deg[k] = (int)adj[k].size();
        int is_sz = 0;
        while (true) {
            int pick = -1, min_d = 999999;
            for (int k = 0; k < N; ++k) {
                if (alive[k] && deg[k] < min_d) {
                    min_d = deg[k];
                    pick = k;
                    if (min_d == 0) break;
                }
            }
            if (pick < 0) break;
            ++is_sz;
            alive[pick] = 0;
            for (int u : adj[pick]) {
                if (alive[u]) {
                    alive[u] = 0;
                    for (int w : adj[u]) {
                        if (alive[w]) --deg[w];
                    }
                }
            }
        }
        if (is_sz > best_greedy || (is_sz == best_greedy && edges < best_edges)) {
            best_greedy = is_sz;
            best_edges = edges;
            best_phi = phi;
        }
    }
    res.best_k1_edges = best_edges;
    res.best_k1_greedy = best_greedy;
    res.best_phi = best_phi;
}

struct Candidate {
    int N;
    string family;
    string desc;
    bool is_cyclic;
    array<int, 5> gen;
    array<array<int, 5>, 5> M;
    EvalResult ev;
};

static string cand_key(const Candidate& c) {
    std::ostringstream os;
    os << c.N << "|" << c.is_cyclic << "|";
    if (c.is_cyclic) {
        for (int i = 0; i < 5; ++i) os << c.gen[i] << ",";
    } else {
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j) os << c.M[i][j] << ",";
    }
    os << "|";
    for (int i = 0; i < 5; ++i) os << c.ev.best_v[i] << ",";
    return os.str();
}

int main(int argc, char** argv) {
    bool trapfree_only = (argc > 1 && string(argv[1]) == "--trapfree");
    int n_threads = trapfree_only ? 10 : 16;
    omp_set_num_threads(n_threads);
    double t0 = omp_get_wtime();
    init_valid_shifts(trapfree_only);
    std::printf("K5 5D Non-Decoupled Lattice Scanner starting (%d threads, trapfree=%d, %zu valid antipodal shifts)\n",
                n_threads, trapfree_only ? 1 : 0, VALID_SHIFTS.size());
    std::fflush(stdout);

    vector<Candidate> pool;
    const float RMIN_CUT = 1.82f;
    const float RK5_CUT = 1.72f;

    // =========================================================================
    // FAMILY A1: Exhaustive Power-Cyclic (1, g, g^2, g^3, g^4) mod N, N in [114, 152]
    // =========================================================================
    {
        double ta = omp_get_wtime();
        vector<Candidate> local_cands;
        #pragma omp parallel
        {
            vector<float> Dbuf(V7);
            vector<array<float, 5>> pts;
            vector<Candidate> thr;
            #pragma omp for schedule(dynamic, 1)
            for (int N = 114; N <= 152; ++N) {
                for (int g = 2; g < N; ++g) {
                    if (std::gcd(g, N) != 1) continue;
                    array<int, 5> a;
                    a[0] = 1;
                    for (int i = 1; i < 5; ++i) a[i] = (int)((1LL * a[i-1] * g) % N);
                    float rmin = cyclic_r_min(N, a);
                    if (rmin < 1.78f) continue;
                    build_cyclic_pts(N, a, pts);
                    EvalResult ev = evaluate_all_shifts(pts, rmin, Dbuf.data());
                    if (ev.r_k5 >= RK5_CUT) {
                        Candidate c;
                        c.N = N;
                        c.family = "A1_power_cyclic";
                        c.desc = "pow(N=" + std::to_string(N) + ",g=" + std::to_string(g) + ")";
                        c.is_cyclic = true;
                        c.gen = a;
                        c.ev = ev;
                        thr.push_back(c);
                    }
                }
            }
            #pragma omp critical
            local_cands.insert(local_cands.end(), thr.begin(), thr.end());
        }
        std::sort(local_cands.begin(), local_cands.end(),
                  [](const Candidate& x, const Candidate& y){ return x.ev.r_k5 > y.ev.r_k5; });
        std::printf("[A1 Power-Cyclic] %zu hits (r_k5 >= %.2f) in %.2fs",
                    local_cands.size(), RK5_CUT, omp_get_wtime() - ta);
        if (!local_cands.empty()) {
            const auto& b = local_cands[0];
            std::printf(" | best: %s r_min=%.4f r_k5=%.4f v=[%d,%d,%d,%d,%d]",
                        b.desc.c_str(), b.ev.r_min, b.ev.r_k5,
                        b.ev.best_v[0], b.ev.best_v[1], b.ev.best_v[2], b.ev.best_v[3], b.ev.best_v[4]);
        }
        std::printf("\n");
        std::fflush(stdout);
        for (size_t i = 0; i < std::min<size_t>(local_cands.size(), 80); ++i) pool.push_back(local_cands[i]);
    }

    // =========================================================================
    // FAMILY A2: Exhaustive Negacyclic & Cyclic Dual Polynomials p_5(T), c_i in [-3..3]
    //            plus 500,000 Sparse 5x5 Dual Integer Matrices (incl. Toeplitz)
    // =========================================================================
    {
        double ta = omp_get_wtime();
        vector<Candidate> local_cands;
        #pragma omp parallel
        {
            vector<float> Dbuf(V7);
            vector<array<float, 5>> pts;
            vector<Candidate> thr;

            // A2a: Exhaustive Negacyclic (sign = -1) and Cyclic (sign = +1), 7^5 = 16,807 each
            #pragma omp for schedule(dynamic, 64)
            for (int code = 0; code < 16807 * 2; ++code) {
                int sign = (code < 16807) ? -1 : 1;
                int tmp = code % 16807;
                int c[5];
                for (int i = 0; i < 5; ++i) { c[i] = (tmp % 7) - 3; tmp /= 7; }
                // Canonical first nonzero > 0
                int fnz = 0;
                for (int i = 0; i < 5; ++i) if (c[i] != 0) { fnz = c[i]; break; }
                if (fnz <= 0) continue;

                array<array<long long, 5>, 5> Mll, H;
                for (int r = 0; r < 5; ++r) {
                    for (int col = 0; col < 5; ++col) {
                        int idx = col - r;
                        if (idx >= 0) Mll[r][col] = c[idx];
                        else Mll[r][col] = sign * c[idx + 5];
                    }
                }
                long long det = compute_hnf5(Mll, H);
                if (det < 114 || det > 152) continue;
                int N = (int)det;
                if (!build_hnf_pts(H, N, pts)) continue;
                float rmin = pts_r_min(pts);
                if (rmin < 1.75f) continue;
                EvalResult ev = evaluate_all_shifts(pts, rmin, Dbuf.data());
                if (ev.r_k5 >= RK5_CUT) {
                    Candidate cd;
                    cd.N = N;
                    cd.family = (sign == -1) ? "A2_negacyclic" : "A2_cyclic_poly";
                    std::ostringstream os;
                    os << (sign == -1 ? "neg(" : "cyc(") << c[0] << "," << c[1] << "," << c[2] << "," << c[3] << "," << c[4] << ")_N" << N;
                    cd.desc = os.str();
                    cd.is_cyclic = false;
                    for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) cd.M[i][j] = (int)Mll[i][j];
                    cd.ev = ev;
                    thr.push_back(cd);
                }
            }

            // A2b: 400,000 Random Sparse 5x5 Dual Matrices (Toeplitz + general sparse)
            int tid = omp_get_thread_num();
            std::mt19937_64 rng(0xC7A2BEEF0000ULL + tid * 1337ULL);
            #pragma omp for schedule(dynamic, 1000)
            for (int it = 0; it < 400000; ++it) {
                array<array<long long, 5>, 5> Mll, H;
                if (it < 100000) {
                    // Toeplitz: 9 diagonals in [-3..3]
                    int diag[9];
                    for (int d = 0; d < 9; ++d) {
                        int r = (int)(rng() % 9);
                        diag[d] = (r < 3) ? 0 : ((int)(rng() % 7) - 3);
                    }
                    for (int i = 0; i < 5; ++i)
                        for (int j = 0; j < 5; ++j) Mll[i][j] = diag[j - i + 4];
                } else {
                    // General sparse integer matrix with diagonal bias
                    for (int i = 0; i < 5; ++i) {
                        for (int j = 0; j < 5; ++j) {
                            int r = (int)(rng() % 100);
                            if (i == j) {
                                static const int dvals[6] = {-3,-2,-1,1,2,3};
                                Mll[i][j] = dvals[rng() % 6];
                            } else if (r < 45) {
                                Mll[i][j] = 0;
                            } else if (r < 85) {
                                Mll[i][j] = (rng() & 1) ? 1 : -1;
                            } else {
                                Mll[i][j] = (rng() & 1) ? 2 : -2;
                            }
                        }
                    }
                }
                long long det = compute_hnf5(Mll, H);
                if (det < 114 || det > 152) continue;
                int N = (int)det;
                if (!build_hnf_pts(H, N, pts)) continue;
                float rmin = pts_r_min(pts);
                if (rmin < 1.85f) continue;
                EvalResult ev = evaluate_all_shifts(pts, rmin, Dbuf.data());
                if (ev.r_k5 >= 1.80f) {
                    Candidate cd;
                    cd.N = N;
                    cd.family = (it < 100000) ? "A2_toeplitz" : "A2_sparse_dual";
                    cd.desc = cd.family + "_N" + std::to_string(N) + "_id" + std::to_string(it);
                    cd.is_cyclic = false;
                    for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) cd.M[i][j] = (int)Mll[i][j];
                    cd.ev = ev;
                    thr.push_back(cd);
                }
            }
            #pragma omp critical
            local_cands.insert(local_cands.end(), thr.begin(), thr.end());
        }
        std::sort(local_cands.begin(), local_cands.end(),
                  [](const Candidate& x, const Candidate& y){ return x.ev.r_k5 > y.ev.r_k5; });
        std::printf("[A2 Dual Matrices] %zu hits in %.2fs", local_cands.size(), omp_get_wtime() - ta);
        if (!local_cands.empty()) {
            const auto& b = local_cands[0];
            std::printf(" | best: %s r_min=%.4f r_k5=%.4f v=[%d,%d,%d,%d,%d]",
                        b.desc.c_str(), b.ev.r_min, b.ev.r_k5,
                        b.ev.best_v[0], b.ev.best_v[1], b.ev.best_v[2], b.ev.best_v[3], b.ev.best_v[4]);
        }
        std::printf("\n");
        std::fflush(stdout);
        for (size_t i = 0; i < std::min<size_t>(local_cands.size(), 80); ++i) pool.push_back(local_cands[i]);
    }

    // =========================================================================
    // FAMILY A3: Index-3 Sublattices of High-r_min 3N Lattices (3N in [342, 435])
    // =========================================================================
    {
        double ta = omp_get_wtime();
        vector<Candidate> local_cands;
        #pragma omp parallel
        {
            vector<float> Dbuf(V7);
            vector<array<float, 5>> pts;
            vector<Candidate> thr;

            // A3a: Power-cyclic 3N lattices -> index-3 sublattice = cyclic N lattice (a mod N)!
            #pragma omp for schedule(dynamic, 1)
            for (int N = 114; N <= 145; ++N) {
                int M3 = 3 * N;
                for (int g = 2; g < M3; ++g) {
                    if (std::gcd(g, M3) != 1) continue;
                    array<int, 5> a3;
                    a3[0] = 1;
                    for (int i = 1; i < 5; ++i) a3[i] = (int)((1LL * a3[i-1] * g) % M3);
                    float rmin3 = cyclic_r_min(M3, a3);
                    if (rmin3 < 1.88f) continue;
                    // Index-3 sublattice has generator a0[i] = a3[i] % N
                    array<int, 5> a0;
                    for (int i = 0; i < 5; ++i) a0[i] = a3[i] % N;
                    float rmin0 = cyclic_r_min(N, a0);
                    if (rmin0 < 1.85f) continue;
                    build_cyclic_pts(N, a0, pts);
                    EvalResult ev = evaluate_all_shifts(pts, rmin0, Dbuf.data());
                    if (ev.r_k5 >= RK5_CUT) {
                        Candidate c;
                        c.N = N;
                        c.family = "A3_idx3_pow";
                        c.desc = "idx3_pow(3N=" + std::to_string(M3) + ",g=" + std::to_string(g) + ",r3=" + std::to_string((int)(rmin3*1000)) + ")";
                        c.is_cyclic = true;
                        c.gen = a0;
                        c.ev = ev;
                        thr.push_back(c);
                    }
                }
            }

            // A3b: Negacyclic 3N dual matrices near B_5 (det in [342, 435], 3 | det),
            //      then take ALL index-3 sublattices (multiply any non-zero mod-3 combination row by 3)!
            #pragma omp for schedule(dynamic, 64)
            for (int code = 0; code < 16807; ++code) {
                int tmp = code;
                int c[5];
                for (int i = 0; i < 5; ++i) { c[i] = (tmp % 7) - 3; tmp /= 7; }
                int fnz = 0;
                for (int i = 0; i < 5; ++i) if (c[i] != 0) { fnz = c[i]; break; }
                if (fnz <= 0) continue;
                array<array<long long, 5>, 5> Mll, H;
                for (int r = 0; r < 5; ++r) {
                    for (int col = 0; col < 5; ++col) {
                        int idx = col - r;
                        Mll[r][col] = (idx >= 0) ? c[idx] : -c[idx + 5];
                    }
                }
                long long det = compute_hnf5(Mll, H);
                if (det < 342 || det > 435 || (det % 3 != 0)) continue;
                if (!build_hnf_pts(H, (int)det, pts)) continue;
                float rmin3 = pts_r_min(pts);
                if (rmin3 < 1.90f) continue;

                // Extract index-3 sublattice: if H[k][k] divisible by 3, replace H_sub row k?
                // Wait: for M x in 7Z^5, a sublattice of index 3 is defined by a dual vector u in Z^5\3Z^5
                // with u . m = 0 (mod 3) where m = M x / 7. In HNF coordinates, any i with 3 | H[i][i]
                // gives a sublattice by restricting m_i = 0 (mod 3) => dividing H[i][i] by 3!
                // More generally, any index-3 sublattice of Lambda = (7 H^-1 Z^5)/7Z^5 corresponds to
                // multiplying H on the left by a det-1/3 matrix? Wait: |Lambda| = det(H), so an index-3
                // sublattice has size N = det(H)/3, i.e., its dual matrix M_sub has det = det(H)/3!
                // Wait: if H_sub = diag(..., H[i][i]/3, ...) divides row i of H by 3 (when 3 | all entries of row i? No!).
                // Careful! In primal coordinates, Lambda_0 subset Lambda_3N iff M_0 = Q * M_3N with det(Q) = 1/3,
                // i.e. 3 M_0 = P * M_3N where P is integer with det(P) = 3^4 = 81!
                // Equivalently, pick ANY integer vector w in {0,1,2}^5 \ {0} such that w^T M_3N == 0 (mod 3)!
                // Wait: since 3 | det(M_3N), the mod-3 left kernel of M_3N is non-empty!
                // For any nonzero w in ker_3(M_3N^T), the vector v_dual = (w^T M_3N) / 3 is an INTEGER row!
                // Replacing any row i (with w_i != 0) of M_3N by v_dual gives an integer matrix M_sub
                // with det(M_sub) = det(M_3N) / 3 whose lattice Lambda_sub is an EXACT index-3 sublattice of Lambda_3N!
                for (int wcode = 1; wcode < 243; ++wcode) {
                    int wt = wcode;
                    int w[5];
                    int first_w = -1;
                    for (int i = 0; i < 5; ++i) {
                        w[i] = wt % 3; wt /= 3;
                        if (w[i] != 0 && first_w == -1) first_w = i;
                    }
                    if (w[first_w] != 1) continue; // canonical up to scalar mod 3
                    long long new_row[5];
                    bool div3 = true;
                    for (int j = 0; j < 5; ++j) {
                        long long s = 0;
                        for (int i = 0; i < 5; ++i) s += w[i] * Mll[i][j];
                        if (s % 3 != 0) { div3 = false; break; }
                        new_row[j] = s / 3;
                    }
                    if (!div3) continue;
                    array<array<long long, 5>, 5> Msub = Mll, Hsub;
                    for (int j = 0; j < 5; ++j) Msub[first_w][j] = new_row[j];
                    long long det_sub = compute_hnf5(Msub, Hsub);
                    if (det_sub != det / 3) continue;
                    int N = (int)det_sub;
                    vector<array<float, 5>> pts0;
                    if (!build_hnf_pts(Hsub, N, pts0)) continue;
                    float rmin0 = pts_r_min(pts0);
                    if (rmin0 < 1.90f) continue;
                    EvalResult ev = evaluate_all_shifts(pts0, rmin0, Dbuf.data());
                    if (ev.r_k5 >= RK5_CUT) {
                        Candidate cd;
                        cd.N = N;
                        cd.family = "A3_idx3_neg";
                        std::ostringstream os;
                        os << "idx3_neg(" << c[0] << "," << c[1] << "," << c[2] << "," << c[3] << "," << c[4]
                           << ")_3N" << det << "_r3=" << (int)(rmin3*1000);
                        cd.desc = os.str();
                        cd.is_cyclic = false;
                        for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) cd.M[i][j] = (int)Msub[i][j];
                        cd.ev = ev;
                        thr.push_back(cd);
                    }
                }
            }

            #pragma omp critical
            local_cands.insert(local_cands.end(), thr.begin(), thr.end());
        }
        std::sort(local_cands.begin(), local_cands.end(),
                  [](const Candidate& x, const Candidate& y){ return x.ev.r_k5 > y.ev.r_k5; });
        std::printf("[A3 Index-3 Sublattices] %zu hits in %.2fs", local_cands.size(), omp_get_wtime() - ta);
        if (!local_cands.empty()) {
            const auto& b = local_cands[0];
            std::printf(" | best: %s r_min=%.4f r_k5=%.4f v=[%d,%d,%d,%d,%d]",
                        b.desc.c_str(), b.ev.r_min, b.ev.r_k5,
                        b.ev.best_v[0], b.ev.best_v[1], b.ev.best_v[2], b.ev.best_v[3], b.ev.best_v[4]);
        }
        std::printf("\n");
        std::fflush(stdout);
        for (size_t i = 0; i < std::min<size_t>(local_cands.size(), 80); ++i) pool.push_back(local_cands[i]);
    }

    // =========================================================================
    // FAMILY A4: Massive General Cyclic Sampling (8,000,000 samples across N in [114, 148])
    //            + Multi-Restart SA Hill-Climb Directly Maximizing r_K5(Lambda, v)
    // =========================================================================
    {
        double ta = omp_get_wtime();
        vector<Candidate> local_cands;
        const int SAMPLES_PER_N = 250000; // 35 * 250,000 = 8.75M fast r_min screens!
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::mt19937_64 rng(0xC7A40001ULL + tid * 999983ULL);
            vector<float> Dbuf(V7);
            vector<array<float, 5>> pts;
            vector<Candidate> thr;

            #pragma omp for schedule(dynamic, 1)
            for (int N = 114; N <= 148; ++N) {
                float best_N_rk5 = 0.0f;
                for (int it = 0; it < SAMPLES_PER_N; ++it) {
                    array<int, 5> a;
                    a[0] = 1;
                    for (int i = 1; i < 5; ++i) a[i] = 1 + (int)(rng() % (N - 1));
                    float rmin = cyclic_r_min(N, a);
                    if (rmin < 1.92f) continue;
                    build_cyclic_pts(N, a, pts);
                    EvalResult ev = evaluate_all_shifts(pts, rmin, Dbuf.data());
                    if (ev.r_k5 >= std::max(1.88f, best_N_rk5 - 0.04f)) {
                        if (ev.r_k5 > best_N_rk5) best_N_rk5 = ev.r_k5;
                        Candidate c;
                        c.N = N;
                        c.family = "A4_rand_cyclic";
                        std::ostringstream os;
                        os << "cycN" << N << "(" << a[0] << "," << a[1] << "," << a[2] << "," << a[3] << "," << a[4] << ")";
                        c.desc = os.str();
                        c.is_cyclic = true;
                        c.gen = a;
                        c.ev = ev;
                        thr.push_back(c);
                    }
                }
            }
            #pragma omp critical
            local_cands.insert(local_cands.end(), thr.begin(), thr.end());
        }
        std::sort(local_cands.begin(), local_cands.end(),
                  [](const Candidate& x, const Candidate& y){ return x.ev.r_k5 > y.ev.r_k5; });
        std::printf("[A4a Random Cyclic (8.75M)] %zu high-r_k5 hits in %.2fs",
                    local_cands.size(), omp_get_wtime() - ta);
        if (!local_cands.empty()) {
            const auto& b = local_cands[0];
            std::printf(" | best: %s r_min=%.4f r_k5=%.4f v=[%d,%d,%d,%d,%d]",
                        b.desc.c_str(), b.ev.r_min, b.ev.r_k5,
                        b.ev.best_v[0], b.ev.best_v[1], b.ev.best_v[2], b.ev.best_v[3], b.ev.best_v[4]);
        }
        std::printf("\n");
        std::fflush(stdout);

        // Keep top 4 per N from A4a as SA seeds
        std::map<int, vector<Candidate>> by_N;
        for (const auto& c : local_cands) {
            if (by_N[c.N].size() < 4) by_N[c.N].push_back(c);
        }
        for (auto& kv : by_N)
            for (auto& c : kv.second) pool.push_back(c);

        // A4b: Deep Hill-Climb / SA directly maximizing r_k5 across N in [115, 145]
        double tb = omp_get_wtime();
        vector<Candidate> sa_cands;
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::mt19937_64 rng(0x5A5A1234ULL + tid * 31337ULL);
            std::uniform_real_distribution<float> uni(0.0f, 1.0f);
            vector<float> Dbuf(V7);
            vector<array<float, 5>> pts;
            vector<Candidate> thr;

            #pragma omp for schedule(dynamic, 1)
            for (int N = 115; N <= 145; ++N) {
                vector<array<int, 5>> starts;
                auto itN = by_N.find(N);
                if (itN != by_N.end()) {
                    for (const auto& c : itN->second) starts.push_back(c.gen);
                }
                while (starts.size() < 6) {
                    array<int, 5> a; a[0] = 1;
                    for (int i = 1; i < 5; ++i) a[i] = 1 + (int)(rng() % (N - 1));
                    starts.push_back(a);
                }

                Candidate best_N;
                best_N.ev.r_k5 = -1.0f;

                for (const auto& st : starts) {
                    array<int, 5> cur = st;
                    float cur_rmin = cyclic_r_min(N, cur);
                    build_cyclic_pts(N, cur, pts);
                    EvalResult cur_ev = evaluate_all_shifts(pts, cur_rmin, Dbuf.data());
                    float cur_sc = cur_ev.r_k5;

                    if (cur_sc > best_N.ev.r_k5) {
                        best_N.N = N; best_N.family = "A4b_SA_cyclic";
                        best_N.is_cyclic = true; best_N.gen = cur; best_N.ev = cur_ev;
                    }

                    const int STEPS = 2500;
                    for (int step = 0; step < STEPS; ++step) {
                        float T = 0.04f * std::pow(0.01f, (float)step / STEPS);
                        array<int, 5> nxt = cur;
                        int mode = (int)(rng() % 10);
                        if (mode < 6) {
                            // Local step +-1..+-5 on one coord
                            int idx = 1 + (int)(rng() % 4);
                            int delta = (int)(rng() % 11) - 5;
                            if (delta == 0) delta = 1;
                            nxt[idx] = (nxt[idx] + delta + N) % N;
                            if (nxt[idx] == 0) nxt[idx] = 1;
                        } else if (mode < 9) {
                            // Local step on two coords
                            for (int k = 0; k < 2; ++k) {
                                int idx = 1 + (int)(rng() % 4);
                                int delta = (int)(rng() % 7) - 3;
                                if (delta == 0) delta = 1;
                                nxt[idx] = (nxt[idx] + delta + N) % N;
                                if (nxt[idx] == 0) nxt[idx] = 1;
                            }
                        } else {
                            // Global jump on one coord
                            int idx = 1 + (int)(rng() % 4);
                            nxt[idx] = 1 + (int)(rng() % (N - 1));
                        }
                        float nrmin = cyclic_r_min(N, nxt);
                        if (nrmin < cur_sc - 0.12f) continue; // fast reject
                        build_cyclic_pts(N, nxt, pts);
                        EvalResult nev = evaluate_all_shifts(pts, nrmin, Dbuf.data());
                        float nsc = nev.r_k5;
                        if (nsc >= cur_sc || uni(rng) < std::exp((nsc - cur_sc) / T)) {
                            cur = nxt;
                            cur_sc = nsc;
                            cur_ev = nev;
                            if (nsc > best_N.ev.r_k5) {
                                best_N.N = N; best_N.family = "A4b_SA_cyclic";
                                best_N.is_cyclic = true; best_N.gen = cur; best_N.ev = nev;
                            }
                        }
                    }
                }
                if (best_N.ev.r_k5 > 0.0f) {
                    std::ostringstream os;
                    os << "SA_N" << best_N.N << "(" << best_N.gen[0] << "," << best_N.gen[1] << ","
                       << best_N.gen[2] << "," << best_N.gen[3] << "," << best_N.gen[4] << ")";
                    best_N.desc = os.str();
                    thr.push_back(best_N);
                }
            }
            #pragma omp critical
            sa_cands.insert(sa_cands.end(), thr.begin(), thr.end());
        }
        std::sort(sa_cands.begin(), sa_cands.end(),
                  [](const Candidate& x, const Candidate& y){ return x.ev.r_k5 > y.ev.r_k5; });
        std::printf("[A4b SA Hill-Climb (N=115..145)] %zu optimized lattices in %.2fs",
                    sa_cands.size(), omp_get_wtime() - tb);
        if (!sa_cands.empty()) {
            const auto& b = sa_cands[0];
            std::printf(" | best: %s r_min=%.4f r_k5=%.4f v=[%d,%d,%d,%d,%d]",
                        b.desc.c_str(), b.ev.r_min, b.ev.r_k5,
                        b.ev.best_v[0], b.ev.best_v[1], b.ev.best_v[2], b.ev.best_v[3], b.ev.best_v[4]);
        }
        std::printf("\n");
        std::fflush(stdout);
        for (auto& c : sa_cands) pool.push_back(c);
    }

    // =========================================================================
    // DEDUPLICATE, EVALUATE K=1 DISCRETE G_v^(5) COLLISIONS & GREEDY IS ON TOP POOL
    // =========================================================================
    std::map<string, Candidate> uniq;
    for (const auto& c : pool) {
        string k = cand_key(c);
        auto it = uniq.find(k);
        if (it == uniq.end() || c.ev.r_k5 > it->second.ev.r_k5) uniq[k] = c;
    }
    vector<Candidate> all;
    all.reserve(uniq.size());
    for (auto& kv : uniq) all.push_back(kv.second);

    // Evaluate K=1 discrete G_v^(5) on ALL deduplicated candidates in parallel
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < (int)all.size(); ++i) {
        vector<array<float, 5>> pts;
        if (all[i].is_cyclic) {
            build_cyclic_pts(all[i].N, all[i].gen, pts);
        } else {
            array<array<long long, 5>, 5> Mll, H;
            for (int r = 0; r < 5; ++r) for (int c = 0; c < 5; ++c) Mll[r][c] = all[i].M[r][c];
            compute_hnf5(Mll, H);
            build_hnf_pts(H, all[i].N, pts);
        }
        evaluate_k1_discrete(pts, all[i].ev.best_v, all[i].ev, 1234567ULL + i * 97ULL);
    }

    // Print summary sorted by r_k5 AND sorted by best_k1_greedy!
    vector<Candidate> by_rk5 = all;
    std::sort(by_rk5.begin(), by_rk5.end(), [](const Candidate& x, const Candidate& y) {
        if (std::fabs(x.ev.r_k5 - y.ev.r_k5) > 1e-5f) return x.ev.r_k5 > y.ev.r_k5;
        return x.N > y.N;
    });

    std::printf("\n=== TOP 25 CANDIDATES BY EXACT r_K5(Lambda, v) ===\n");
    for (size_t i = 0; i < std::min<size_t>(25, by_rk5.size()); ++i) {
        const auto& c = by_rk5[i];
        std::printf(" %2zu. N=%3d %-16s %-34s r_min=%.4f r_K5=%.4f (d2v=%.4f d3v=%.4f) v=[%d,%d,%d,%d,%d] K1: greedy=%3d E=%3d\n",
                    i + 1, c.N, c.family.c_str(), c.desc.c_str(),
                    c.ev.r_min, c.ev.r_k5, c.ev.d2v, c.ev.d3v,
                    c.ev.best_v[0], c.ev.best_v[1], c.ev.best_v[2], c.ev.best_v[3], c.ev.best_v[4],
                    c.ev.best_k1_greedy, c.ev.best_k1_edges);
    }

    vector<Candidate> by_k1 = all;
    std::sort(by_k1.begin(), by_k1.end(), [](const Candidate& x, const Candidate& y) {
        if (x.ev.best_k1_greedy != y.ev.best_k1_greedy) return x.ev.best_k1_greedy > y.ev.best_k1_greedy;
        if (x.ev.best_k1_edges != y.ev.best_k1_edges) return x.ev.best_k1_edges < y.ev.best_k1_edges;
        return x.ev.r_k5 > y.ev.r_k5;
    });

    std::printf("\n=== TOP 25 CANDIDATES BY K=1 DISCRETE G_v^(5) GREEDY IS ===\n");
    for (size_t i = 0; i < std::min<size_t>(25, by_k1.size()); ++i) {
        const auto& c = by_k1[i];
        std::printf(" %2zu. N=%3d %-16s %-34s K1: greedy=%3d E=%3d | r_min=%.4f r_K5=%.4f v=[%d,%d,%d,%d,%d]\n",
                    i + 1, c.N, c.family.c_str(), c.desc.c_str(),
                    c.ev.best_k1_greedy, c.ev.best_k1_edges,
                    c.ev.r_min, c.ev.r_k5,
                    c.ev.best_v[0], c.ev.best_v[1], c.ev.best_v[2], c.ev.best_v[3], c.ev.best_v[4]);
    }

    // Export top 60 combined (top 30 by r_k5 + top 30 by k1_greedy + best per N) to JSON
    std::map<string, Candidate> export_map;
    for (size_t i = 0; i < std::min<size_t>(35, by_rk5.size()); ++i) export_map[cand_key(by_rk5[i])] = by_rk5[i];
    for (size_t i = 0; i < std::min<size_t>(35, by_k1.size()); ++i) export_map[cand_key(by_k1[i])] = by_k1[i];
    // Best per N by r_k5 for N in [115, 145]
    std::map<int, Candidate> best_per_N;
    for (const auto& c : by_rk5) {
        if (best_per_N.find(c.N) == best_per_N.end()) best_per_N[c.N] = c;
    }
    for (auto& kv : best_per_N) export_map[cand_key(kv.second)] = kv.second;

    vector<Candidate> exp_list;
    for (auto& kv : export_map) exp_list.push_back(kv.second);
    std::sort(exp_list.begin(), exp_list.end(), [](const Candidate& x, const Candidate& y) {
        if (x.ev.best_k1_greedy != y.ev.best_k1_greedy) return x.ev.best_k1_greedy > y.ev.best_k1_greedy;
        return x.ev.r_k5 > y.ev.r_k5;
    });

    string out_path = trapfree_only
        ? "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/wave_shard/k5_trapfree_candidates.json"
        : "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/wave_shard/k5_lattice_candidates.json";
    std::ofstream ofs(out_path);
    ofs << std::fixed << std::setprecision(6);
    ofs << "[\n";
    for (size_t i = 0; i < exp_list.size(); ++i) {
        const auto& c = exp_list[i];
        ofs << "  {\n";
        ofs << "    \"N\": " << c.N << ",\n";
        ofs << "    \"family\": \"" << c.family << "\",\n";
        ofs << "    \"desc\": \"" << c.desc << "\",\n";
        ofs << "    \"is_cyclic\": " << (c.is_cyclic ? "true" : "false") << ",\n";
        ofs << "    \"gen\": [" << c.gen[0] << "," << c.gen[1] << "," << c.gen[2] << "," << c.gen[3] << "," << c.gen[4] << "],\n";
        ofs << "    \"M\": [";
        for (int r = 0; r < 5; ++r) {
            ofs << "[" << c.M[r][0] << "," << c.M[r][1] << "," << c.M[r][2] << "," << c.M[r][3] << "," << c.M[r][4] << "]";
            if (r < 4) ofs << ",";
        }
        ofs << "],\n";
        ofs << "    \"v\": [" << c.ev.best_v[0] << "," << c.ev.best_v[1] << "," << c.ev.best_v[2] << "," << c.ev.best_v[3] << "," << c.ev.best_v[4] << "],\n";
        ofs << "    \"r_min\": " << c.ev.r_min << ",\n";
        ofs << "    \"r_k5\": " << c.ev.r_k5 << ",\n";
        ofs << "    \"d2v\": " << c.ev.d2v << ",\n";
        ofs << "    \"d3v\": " << c.ev.d3v << ",\n";
        ofs << "    \"k1_greedy\": " << c.ev.best_k1_greedy << ",\n";
        ofs << "    \"k1_edges\": " << c.ev.best_k1_edges << ",\n";
        ofs << "    \"best_phi\": [" << c.ev.best_phi[0] << "," << c.ev.best_phi[1] << "," << c.ev.best_phi[2] << "," << c.ev.best_phi[3] << "," << c.ev.best_phi[4] << "]\n";
        ofs << "  }" << (i + 1 < exp_list.size() ? "," : "") << "\n";
    }
    ofs << "]\n";
    ofs.close();

    std::printf("\nExported %zu unique candidates to %s | Total elapsed: %.2fs\n",
                exp_list.size(), out_path.c_str(), omp_get_wtime() - t0);
    std::fflush(stdout);
    return 0;
}
