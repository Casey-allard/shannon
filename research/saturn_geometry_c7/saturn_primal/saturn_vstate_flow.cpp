#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double TWO_PI = 2.0 * PI;

// ============================================================================
// Basic C_7^{\boxtimes d} geometry helpers
// ============================================================================

inline double wrap7(double x) {
    double r = std::fmod(x, 7.0);
    if (r < 0.0) r += 7.0;
    return r;
}

inline uint8_t round7(double x) {
    int v = static_cast<int>(std::floor(wrap7(x) + 0.5));
    if (v >= 7) v -= 7;
    if (v < 0) v += 7;
    return static_cast<uint8_t>(v);
}

inline bool lee_adj_arr(const uint8_t* a, const uint8_t* b, int d) {
    for (int j = 0; j < d; ++j) {
        int diff = std::abs(static_cast<int>(a[j]) - static_cast<int>(b[j]));
        if (diff > 1 && diff < 6) return false;
    }
    return true; // includes a == b
}

inline double cont_overlap_arr(const double* u, const double* v, int d) {
    double max_d = 0.0;
    for (int j = 0; j < d; ++j) {
        double diff = std::fabs(u[j] - v[j]);
        if (diff > 3.5) diff = 7.0 - diff;
        if (diff > max_d) max_d = diff;
        if (max_d >= 2.0) return 0.0;
    }
    double ov = 2.0 - max_d;
    return ov * ov;
}

inline int pow7_int(int d) {
    int p = 1;
    for (int i = 0; i < d; ++i) p *= 7;
    return p;
}

inline int encode_z7(const uint8_t* x, int d) {
    int idx = 0;
    for (int j = 0; j < d; ++j) idx = idx * 7 + x[j];
    return idx;
}

inline void decode_z7(int idx, uint8_t* x, int d) {
    for (int j = d - 1; j >= 0; --j) {
        x[j] = static_cast<uint8_t>(idx % 7);
        idx /= 7;
    }
}

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed = 88172645463325252ULL) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        return s = x;
    }
    inline double uniform() {
        return (next() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline double uniform(double lo, double hi) {
        return lo + (hi - lo) * uniform();
    }
    inline int randint(int n) {
        return static_cast<int>(next() % static_cast<uint64_t>(n));
    }
    inline double gauss() {
        double u1 = std::max(1e-12, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(TWO_PI * u2);
    }
};

// ============================================================================
// Exact Hopcroft-Karp Bipartite Maximum Matching -> Exact Bipartite MIS
// ============================================================================
struct BipartiteMISResult {
    std::vector<int> keepA;
    std::vector<int> keepB;
    int mis_size;
};

BipartiteMISResult exact_bipartite_mis(int nA, int nB, const std::vector<std::vector<int>>& adjA) {
    std::vector<int> matchA(nA, -1), matchB(nB, -1), dist(nA, -1);
    auto bfs = [&]() -> bool {
        std::queue<int> q;
        bool found = false;
        for (int u = 0; u < nA; ++u) {
            if (matchA[u] == -1) {
                dist[u] = 0;
                q.push(u);
            } else {
                dist[u] = -1;
            }
        }
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            for (int v : adjA[u]) {
                int w = matchB[v];
                if (w == -1) {
                    found = true;
                } else if (dist[w] == -1) {
                    dist[w] = dist[u] + 1;
                    q.push(w);
                }
            }
        }
        return found;
    };

    auto dfs = [&](auto&& self, int u) -> bool {
        for (int v : adjA[u]) {
            int w = matchB[v];
            if (w == -1 || (dist[w] == dist[u] + 1 && self(self, w))) {
                matchA[u] = v;
                matchB[v] = u;
                return true;
            }
        }
        dist[u] = -1;
        return false;
    };

    for (int u = 0; u < nA; ++u) {
        for (int v : adjA[u]) {
            if (matchB[v] == -1) {
                matchA[u] = v;
                matchB[v] = u;
                break;
            }
        }
    }
    while (bfs()) {
        for (int u = 0; u < nA; ++u) {
            if (matchA[u] == -1) dfs(dfs, u);
        }
    }

    std::vector<uint8_t> visA(nA, 0), visB(nB, 0);
    std::queue<int> q;
    for (int u = 0; u < nA; ++u) {
        if (matchA[u] == -1) {
            visA[u] = 1;
            q.push(u);
        }
    }
    while (!q.empty()) {
        int u = q.front();
        q.pop();
        for (int v : adjA[u]) {
            if (!visB[v]) {
                visB[v] = 1;
                if (matchB[v] != -1 && !visA[matchB[v]]) {
                    visA[matchB[v]] = 1;
                    q.push(matchB[v]);
                }
            }
        }
    }

    BipartiteMISResult res;
    for (int u = 0; u < nA; ++u) if (visA[u]) res.keepA.push_back(u);
    for (int v = 0; v < nB; ++v) if (!visB[v]) res.keepB.push_back(v);
    res.mis_size = static_cast<int>(res.keepA.size() + res.keepB.size());
    return res;
}

// ============================================================================
// Fast greedy MIS extraction from a candidate point list in Z_7^d
// ============================================================================
std::vector<int> extract_mis_from_points(const std::vector<int>& pts, int d) {
    int m = static_cast<int>(pts.size());
    if (m == 0) return {};
    std::vector<int> uniq = pts;
    std::sort(uniq.begin(), uniq.end());
    uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
    int n = static_cast<int>(uniq.size());
    std::vector<uint8_t> coords(static_cast<size_t>(n) * d);
    for (int i = 0; i < n; ++i) decode_z7(uniq[i], &coords[static_cast<size_t>(i) * d], d);

    std::vector<std::vector<int>> adj(n);
    std::vector<int> deg(n, 0);
    for (int i = 0; i < n; ++i) {
        const uint8_t* ci = &coords[static_cast<size_t>(i) * d];
        for (int j = i + 1; j < n; ++j) {
            if (lee_adj_arr(ci, &coords[static_cast<size_t>(j) * d], d)) {
                adj[i].push_back(j);
                adj[j].push_back(i);
                deg[i]++;
                deg[j]++;
            }
        }
    }

    std::vector<uint8_t> alive(n, 1);
    std::vector<int> kept;
    kept.reserve(n);
    for (int step = 0; step < n; ++step) {
        int best = -1, best_deg = 1e9;
        for (int i = 0; i < n; ++i) {
            if (alive[i] && deg[i] < best_deg) {
                best_deg = deg[i];
                best = i;
                if (best_deg == 0) break;
            }
        }
        if (best == -1) break;
        kept.push_back(uniq[best]);
        alive[best] = 0;
        for (int nb : adj[best]) {
            if (alive[nb]) {
                alive[nb] = 0;
                for (int nb2 : adj[nb]) {
                    if (alive[nb2]) deg[nb2]--;
                }
            }
        }
    }
    return kept;
}

// ============================================================================
// Evaluate continuous + discrete collision energy of M points in T_7^d
// ============================================================================
struct CloudEval {
    int discrete_edges;
    double cont_energy;
};

CloudEval eval_cloud(const std::vector<double>& U, int M, int d, std::vector<uint8_t>& X_out) {
    X_out.resize(static_cast<size_t>(M) * d);
    for (int i = 0; i < M * d; ++i) X_out[i] = round7(U[i]);
    int edges = 0;
    double ce = 0.0;
    for (int i = 0; i < M; ++i) {
        const uint8_t* xi = &X_out[static_cast<size_t>(i) * d];
        const double* ui = &U[static_cast<size_t>(i) * d];
        for (int j = i + 1; j < M; ++j) {
            if (lee_adj_arr(xi, &X_out[static_cast<size_t>(j) * d], d)) {
                edges++;
            }
            ce += cont_overlap_arr(ui, &U[static_cast<size_t>(j) * d], d);
        }
    }
    return {edges, ce};
}

// Fast O(M) Korobov lattice generator search (translation-invariant in continuous torus!)
std::vector<double> find_best_korobov_w(int d, int M, double time_sec, uint64_t seed) {
    auto t0 = std::chrono::steady_clock::now();
    int nthreads = 16;
    std::vector<std::vector<double>> best_ws(nthreads, std::vector<double>(d, 1.0));
    std::vector<double> best_scores(nthreads, 1e18);

    #pragma omp parallel for num_threads(nthreads) schedule(static, 1)
    for (int tid = 0; tid < nthreads; ++tid) {
        XorShift64 rng(seed + 700001ULL * (tid + 1));
        std::vector<int> w(d, 1);
        double scale = 7.0 / static_cast<double>(M);
        std::vector<double> u0(d, 0.0), ut(d);

        int iters = 0;
        while (true) {
            if ((iters & 255) == 0) {
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= time_sec) break;
            }
            iters++;
            w[0] = 1;
            for (int j = 1; j < d; ++j) w[j] = 1 + rng.randint(std::max(1, M - 1));

            double ov_sum = 0.0;
            int disc_hits = 0;
            for (int t = 1; t < M; ++t) {
                double max_d = 0.0;
                bool all_le1 = true;
                for (int j = 0; j < d; ++j) {
                    double v = wrap7(scale * static_cast<double>((static_cast<int64_t>(t) * w[j]) % M));
                    double diff = (v > 3.5) ? (7.0 - v) : v;
                    if (diff > max_d) max_d = diff;
                    int rv = round7(v);
                    if (rv > 1 && rv < 6) all_le1 = false;
                }
                if (all_le1) disc_hits++;
                if (max_d < 2.0) {
                    double ov = 2.0 - max_d;
                    ov_sum += ov * ov;
                }
            }
            double sc = disc_hits * 10.0 + ov_sum;
            if (sc < best_scores[tid]) {
                best_scores[tid] = sc;
                for (int j = 0; j < d; ++j) best_ws[tid][j] = static_cast<double>(w[j]);
                if (disc_hits == 0 && ov_sum == 0.0) break;
            }
        }
    }

    int bi = 0;
    for (int tid = 1; tid < nthreads; ++tid) {
        if (best_scores[tid] < best_scores[bi]) bi = tid;
    }
    return best_ws[bi];
}

// ============================================================================
// Engine 1A: Flat Korobov Baseline & 1D Harmonic-Locked Polygonal V-State Curve
// ============================================================================
struct VStateParams {
    int d;
    int M;
    int R;
    int m_fund;
    std::vector<double> w;
    std::vector<double> A;
    std::vector<double> phi;
};

void generate_vstate_cloud(const VStateParams& p, std::vector<double>& U) {
    U.resize(static_cast<size_t>(p.M) * p.d);
    double scale = 7.0 / static_cast<double>(p.M);
    double base_ang = TWO_PI * static_cast<double>(p.m_fund) / static_cast<double>(p.M);
    for (int t = 0; t < p.M; ++t) {
        for (int j = 0; j < p.d; ++j) {
            double val = static_cast<double>(t) * p.w[j];
            for (int r = 0; r < p.R; ++r) {
                double amp = p.A[j * p.R + r];
                if (amp != 0.0) {
                    val += amp * std::sin(base_ang * (r + 1) * t + p.phi[j * p.R + r]);
                }
            }
            U[static_cast<size_t>(t) * p.d + j] = wrap7(scale * val);
        }
    }
}

struct VStateResult {
    int best_edges;
    double best_cont;
    int mis_size;
    int m_fund;
    std::vector<int> mis_pts;
    std::vector<double> w;
};

VStateResult run_vstate_search(int d, int M, int R, bool flat_korobov, double time_sec, uint64_t seed) {
    auto t0 = std::chrono::steady_clock::now();
    // Warm-start with O(M) Korobov search
    std::vector<double> warm_w = find_best_korobov_w(d, M, std::min(0.6, time_sec * 0.25), seed + 99);

    std::vector<int> m_candidates;
    if (flat_korobov) {
        m_candidates = {1};
    } else {
        m_candidates = {2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14};
    }

    int nthreads = 16;
    std::vector<VStateResult> thread_res(nthreads);
    std::atomic<bool> found_zero{false};

    #pragma omp parallel for num_threads(nthreads) schedule(static, 1)
    for (int tid = 0; tid < nthreads; ++tid) {
        XorShift64 rng(seed + 1000003ULL * (tid + 1));
        VStateResult best;
        best.best_edges = 1e9;
        best.best_cont = 1e9;
        best.mis_size = 0;
        best.m_fund = m_candidates[tid % m_candidates.size()];
        best.w = warm_w;

        VStateParams cur;
        cur.d = d;
        cur.M = M;
        cur.R = flat_korobov ? 0 : R;
        cur.m_fund = m_candidates[tid % m_candidates.size()];
        cur.w = warm_w;
        cur.A.assign(d * cur.R, 0.0);
        cur.phi.assign(d * cur.R, 0.0);

        std::vector<double> U;
        std::vector<uint8_t> X;

        int restarts = 0;
        while (!found_zero.load(std::memory_order_relaxed)) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (elapsed >= time_sec) break;

            cur.m_fund = m_candidates[(tid + restarts) % m_candidates.size()];
            if (restarts % 2 == 0) {
                cur.w = warm_w;
            } else {
                cur.w[0] = 1.0;
                for (int j = 1; j < d; ++j) cur.w[j] = static_cast<double>(1 + rng.randint(std::max(1, M - 1)));
            }
            for (int i = 0; i < d * cur.R; ++i) {
                cur.A[i] = (restarts == 0 && tid < 4) ? 0.0 : rng.uniform(-0.25, 0.25);
                cur.phi[i] = rng.uniform(0.0, TWO_PI);
            }

            generate_vstate_cloud(cur, U);
            auto ev = eval_cloud(U, M, d, X);
            if (ev.discrete_edges < best.best_edges) {
                best.best_edges = ev.discrete_edges;
                best.best_cont = ev.cont_energy;
                best.m_fund = cur.m_fund;
                best.w = cur.w;
                if (d <= 7) {
                    std::vector<int> pts(M);
                    for (int i = 0; i < M; ++i) pts[i] = encode_z7(&X[static_cast<size_t>(i) * d], d);
                    best.mis_pts = extract_mis_from_points(pts, d);
                    best.mis_size = static_cast<int>(best.mis_pts.size());
                }
            }
            if (ev.discrete_edges == 0) {
                found_zero.store(true, std::memory_order_relaxed);
                break;
            }

            double cur_obj = ev.discrete_edges + 0.2 * ev.cont_energy;
            double T0 = 3.0, T1 = 0.02;
            int steps = (M <= 120) ? 1000 : (M <= 400 ? 250 : 60);

            for (int step = 0; step < steps; ++step) {
                if (ev.discrete_edges == 0) {
                    found_zero.store(true, std::memory_order_relaxed);
                    break;
                }
                if ((step & 31) == 0) {
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    if (el >= time_sec) break;
                }
                double frac = static_cast<double>(step) / static_cast<double>(steps);
                double temp = T0 * std::pow(T1 / T0, frac);

                VStateParams prop = cur;
                int move_type = flat_korobov ? 0 : rng.randint(10);
                if (move_type < 2) {
                    int j = 1 + rng.randint(d - 1);
                    if (rng.uniform() < 0.5) {
                        prop.w[j] = static_cast<double>(1 + rng.randint(std::max(1, M - 1)));
                    } else {
                        int delta = (rng.uniform() < 0.5 ? 1 : -1) * (1 + rng.randint(3));
                        int nw = static_cast<int>(std::round(prop.w[j])) + delta;
                        nw = ((nw % M) + M) % M;
                        if (nw == 0) nw = 1;
                        prop.w[j] = static_cast<double>(nw);
                    }
                } else if (move_type < 7) {
                    int idx = rng.randint(d * cur.R);
                    prop.A[idx] += rng.gauss() * (0.25 * (1.0 - 0.7 * frac));
                    prop.A[idx] = std::max(-2.5, std::min(2.5, prop.A[idx]));
                } else {
                    int idx = rng.randint(d * cur.R);
                    prop.phi[idx] = std::fmod(prop.phi[idx] + rng.gauss() * 0.7 + TWO_PI, TWO_PI);
                }

                generate_vstate_cloud(prop, U);
                auto pev = eval_cloud(U, M, d, X);
                double prop_obj = pev.discrete_edges + 0.2 * pev.cont_energy;
                double dE = prop_obj - cur_obj;
                if (dE <= 0.0 || rng.uniform() < std::exp(-dE / temp)) {
                    cur = std::move(prop);
                    ev = pev;
                    cur_obj = prop_obj;
                    if (ev.discrete_edges < best.best_edges ||
                        (ev.discrete_edges == best.best_edges && ev.cont_energy < best.best_cont)) {
                        best.best_edges = ev.discrete_edges;
                        best.best_cont = ev.cont_energy;
                        best.m_fund = cur.m_fund;
                        best.w = cur.w;
                        if (d <= 7) {
                            std::vector<int> pts(M);
                            for (int i = 0; i < M; ++i) pts[i] = encode_z7(&X[static_cast<size_t>(i) * d], d);
                            best.mis_pts = extract_mis_from_points(pts, d);
                            best.mis_size = static_cast<int>(best.mis_pts.size());
                        }
                    }
                }
            }
            restarts++;
        }
        thread_res[tid] = std::move(best);
    }

    VStateResult global_best = thread_res[0];
    for (int tid = 1; tid < nthreads; ++tid) {
        if (thread_res[tid].best_edges < global_best.best_edges ||
            (thread_res[tid].best_edges == global_best.best_edges && thread_res[tid].mis_size > global_best.mis_size)) {
            global_best = thread_res[tid];
        }
    }
    return global_best;
}

// ============================================================================
// Engine 1B: Full d-D Incompressible Euler Shear Flow (Chirikov-Rossby Map)
// Exact <a_s, k_s> = 0 => Jacobian determinant === 1 everywhere!
// ============================================================================
struct ShearLayer {
    std::vector<int> k;
    std::vector<double> a;
    double phi;
};

struct EulerShearParams {
    int d;
    int M;
    int L;
    std::vector<double> w;
    std::vector<double> off;
    std::vector<ShearLayer> layers;
};

void project_divergence_free(ShearLayer& sl) {
    double kk = 0.0, ak = 0.0;
    int d = static_cast<int>(sl.k.size());
    for (int j = 0; j < d; ++j) {
        kk += static_cast<double>(sl.k[j]) * sl.k[j];
        ak += sl.a[j] * sl.k[j];
    }
    if (kk > 0.0) {
        double c = ak / kk;
        for (int j = 0; j < d; ++j) sl.a[j] -= c * sl.k[j];
    }
}

double max_divergence_error(const EulerShearParams& p) {
    double mx = 0.0;
    for (const auto& sl : p.layers) {
        double ak = 0.0;
        for (int j = 0; j < p.d; ++j) ak += sl.a[j] * sl.k[j];
        mx = std::max(mx, std::fabs(ak));
    }
    return mx;
}

void generate_euler_cloud(const EulerShearParams& p, std::vector<double>& U) {
    U.resize(static_cast<size_t>(p.M) * p.d);
    double scale = 7.0 / static_cast<double>(p.M);
    for (int t = 0; t < p.M; ++t) {
        for (int j = 0; j < p.d; ++j) {
            U[static_cast<size_t>(t) * p.d + j] = wrap7(scale * (t * p.w[j]) + p.off[j]);
        }
    }
    constexpr double kscale = TWO_PI / 7.0;
    for (int s = 0; s < p.L; ++s) {
        const auto& sl = p.layers[s];
        for (int t = 0; t < p.M; ++t) {
            double* ut = &U[static_cast<size_t>(t) * p.d];
            double dot = 0.0;
            for (int j = 0; j < p.d; ++j) dot += sl.k[j] * ut[j];
            double fac = std::sin(kscale * dot + sl.phi);
            for (int j = 0; j < p.d; ++j) {
                ut[j] = wrap7(ut[j] + sl.a[j] * fac);
            }
        }
    }
}

struct EulerResult {
    int best_edges;
    double best_cont;
    double max_div_err;
    int mis_size;
    std::vector<int> mis_pts;
};

EulerResult run_euler_shear_search(int d, int M, int L, double time_sec, uint64_t seed) {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<double> warm_w = find_best_korobov_w(d, M, std::min(0.6, time_sec * 0.25), seed + 77);

    int nthreads = 16;
    std::vector<EulerResult> thread_res(nthreads);
    std::atomic<bool> found_zero{false};

    #pragma omp parallel for num_threads(nthreads) schedule(static, 1)
    for (int tid = 0; tid < nthreads; ++tid) {
        XorShift64 rng(seed + 2000003ULL * (tid + 1));
        EulerResult best;
        best.best_edges = 1e9;
        best.best_cont = 1e9;
        best.max_div_err = 0.0;
        best.mis_size = 0;

        EulerShearParams cur;
        cur.d = d;
        cur.M = M;
        cur.L = L;
        cur.w = warm_w;
        cur.off.assign(d, 0.0);
        cur.layers.resize(L);

        std::vector<double> U;
        std::vector<uint8_t> X;

        int restarts = 0;
        while (!found_zero.load(std::memory_order_relaxed)) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (elapsed >= time_sec) break;

            cur.w = warm_w;
            for (int j = 0; j < d; ++j) cur.off[j] = (restarts == 0) ? 0.0 : rng.uniform(0.0, 7.0);
            for (int s = 0; s < L; ++s) {
                cur.layers[s].k.resize(d);
                cur.layers[s].a.resize(d);
                int norm2 = 0;
                while (norm2 == 0) {
                    norm2 = 0;
                    for (int j = 0; j < d; ++j) {
                        int kv = rng.randint(5) - 2;
                        cur.layers[s].k[j] = kv;
                        norm2 += kv * kv;
                    }
                }
                for (int j = 0; j < d; ++j) cur.layers[s].a[j] = rng.uniform(-0.2, 0.2);
                project_divergence_free(cur.layers[s]);
                cur.layers[s].phi = rng.uniform(0.0, TWO_PI);
            }

            generate_euler_cloud(cur, U);
            auto ev = eval_cloud(U, M, d, X);
            if (ev.discrete_edges < best.best_edges) {
                best.best_edges = ev.discrete_edges;
                best.best_cont = ev.cont_energy;
                best.max_div_err = max_divergence_error(cur);
                if (d <= 7) {
                    std::vector<int> pts(M);
                    for (int i = 0; i < M; ++i) pts[i] = encode_z7(&X[static_cast<size_t>(i) * d], d);
                    best.mis_pts = extract_mis_from_points(pts, d);
                    best.mis_size = static_cast<int>(best.mis_pts.size());
                }
            }
            if (ev.discrete_edges == 0) {
                found_zero.store(true, std::memory_order_relaxed);
                break;
            }

            double cur_obj = ev.discrete_edges + 0.2 * ev.cont_energy;
            double T0 = 3.0, T1 = 0.02;
            int steps = (M <= 120) ? 800 : (M <= 400 ? 200 : 50);

            for (int step = 0; step < steps; ++step) {
                if (ev.discrete_edges == 0) {
                    found_zero.store(true, std::memory_order_relaxed);
                    break;
                }
                if ((step & 31) == 0) {
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    if (el >= time_sec) break;
                }
                double frac = static_cast<double>(step) / static_cast<double>(steps);
                double temp = T0 * std::pow(T1 / T0, frac);

                EulerShearParams prop = cur;
                int mv = rng.randint(10);
                if (mv < 1) {
                    int j = rng.randint(d);
                    prop.off[j] = wrap7(prop.off[j] + rng.gauss() * 0.4);
                } else if (mv < 3) {
                    int s = rng.randint(L);
                    int norm2 = 0;
                    while (norm2 == 0) {
                        norm2 = 0;
                        for (int j = 0; j < d; ++j) {
                            int kv = rng.randint(5) - 2;
                            prop.layers[s].k[j] = kv;
                            norm2 += kv * kv;
                        }
                    }
                    project_divergence_free(prop.layers[s]);
                } else if (mv < 8) {
                    int s = rng.randint(L);
                    int j = rng.randint(d);
                    prop.layers[s].a[j] += rng.gauss() * (0.2 * (1.0 - 0.6 * frac));
                    prop.layers[s].a[j] = std::max(-1.2, std::min(1.2, prop.layers[s].a[j]));
                    project_divergence_free(prop.layers[s]);
                } else {
                    int s = rng.randint(L);
                    prop.layers[s].phi = std::fmod(prop.layers[s].phi + rng.gauss() * 0.6 + TWO_PI, TWO_PI);
                }

                generate_euler_cloud(prop, U);
                auto pev = eval_cloud(U, M, d, X);
                double prop_obj = pev.discrete_edges + 0.2 * pev.cont_energy;
                double dE = prop_obj - cur_obj;
                if (dE <= 0.0 || rng.uniform() < std::exp(-dE / temp)) {
                    cur = std::move(prop);
                    ev = pev;
                    cur_obj = prop_obj;
                    if (ev.discrete_edges < best.best_edges ||
                        (ev.discrete_edges == best.best_edges && ev.cont_energy < best.best_cont)) {
                        best.best_edges = ev.discrete_edges;
                        best.best_cont = ev.cont_energy;
                        best.max_div_err = max_divergence_error(cur);
                        if (d <= 7) {
                            std::vector<int> pts(M);
                            for (int i = 0; i < M; ++i) pts[i] = encode_z7(&X[static_cast<size_t>(i) * d], d);
                            best.mis_pts = extract_mis_from_points(pts, d);
                            best.mis_size = static_cast<int>(best.mis_pts.size());
                        }
                    }
                }
            }
            restarts++;
        }
        thread_res[tid] = std::move(best);
    }

    EulerResult global_best = thread_res[0];
    for (int tid = 1; tid < nthreads; ++tid) {
        if (thread_res[tid].best_edges < global_best.best_edges ||
            (thread_res[tid].best_edges == global_best.best_edges && thread_res[tid].mis_size > global_best.mis_size)) {
            global_best = thread_res[tid];
        }
    }
    return global_best;
}

// ============================================================================
// Engine 2: Counter-Propagating 2-Flank Rossby / Janus-Epimetheus Horseshoe
// ============================================================================
struct HorseshoeResult {
    int best_size;
    int inner_count;
    int outer_count;
    double best_tau;
    std::vector<int> best_pts;
};

HorseshoeResult run_horseshoe_2flank(
    int d,
    const std::vector<int>& baseA,
    double time_sec,
    uint64_t seed
) {
    auto t0 = std::chrono::steady_clock::now();
    int nA = static_cast<int>(baseA.size());
    std::vector<uint8_t> coordsA(static_cast<size_t>(nA) * d);
    for (int i = 0; i < nA; ++i) decode_z7(baseA[i], &coordsA[static_cast<size_t>(i) * d], d);

    int nthreads = 16;
    std::vector<HorseshoeResult> thread_res(nthreads);

    #pragma omp parallel for num_threads(nthreads) schedule(static, 1)
    for (int tid = 0; tid < nthreads; ++tid) {
        XorShift64 rng(seed + 3000003ULL * (tid + 1));
        HorseshoeResult best;
        best.best_size = nA;
        best.inner_count = nA;
        best.outer_count = 0;
        best.best_tau = 0.0;
        best.best_pts = baseA;

        std::vector<int> perm(d), sgn(d), shift(d);
        std::iota(perm.begin(), perm.end(), 0);

        constexpr int R = 3;
        std::vector<int> ks(R * d);
        std::vector<double> cs(R), phis(R);
        constexpr double kscale = TWO_PI / 7.0;

        while (true) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (elapsed >= time_sec) break;

            for (int j = d - 1; j > 0; --j) std::swap(perm[j], perm[rng.randint(j + 1)]);
            for (int j = 0; j < d; ++j) {
                sgn[j] = (rng.randint(2) == 0) ? 1 : 6;
                shift[j] = rng.randint(7);
            }

            std::vector<int> baseB(nA);
            std::vector<uint8_t> coordsB(static_cast<size_t>(nA) * d);
            for (int i = 0; i < nA; ++i) {
                const uint8_t* ca = &coordsA[static_cast<size_t>(i) * d];
                uint8_t* cb = &coordsB[static_cast<size_t>(i) * d];
                for (int j = 0; j < d; ++j) {
                    cb[j] = static_cast<uint8_t>((ca[perm[j]] * sgn[j] + shift[j]) % 7);
                }
                baseB[i] = encode_z7(cb, d);
            }

            for (int trial = 0; trial < 4; ++trial) {
                for (int r = 0; r < R; ++r) {
                    cs[r] = rng.uniform(-1.0, 1.0);
                    phis[r] = rng.uniform(0.0, TWO_PI);
                    for (int j = 0; j < d; ++j) ks[r * d + j] = rng.randint(5) - 2;
                }
                double tau = (trial == 0) ? -1e9 : rng.uniform(-0.3, 0.3);

                std::vector<int> idxA, idxB;
                idxA.reserve(nA);
                idxB.reserve(nA);
                if (tau < -1e8) {
                    for (int i = 0; i < nA; ++i) { idxA.push_back(i); idxB.push_back(i); }
                } else {
                    for (int i = 0; i < nA; ++i) {
                        const uint8_t* ca = &coordsA[static_cast<size_t>(i) * d];
                        double psi = 0.0;
                        for (int r = 0; r < R; ++r) {
                            int dot = 0;
                            for (int j = 0; j < d; ++j) dot += ks[r * d + j] * ca[j];
                            psi += cs[r] * std::cos(kscale * dot + phis[r]);
                        }
                        if (psi >= tau) idxA.push_back(i);
                    }
                    for (int i = 0; i < nA; ++i) {
                        const uint8_t* cb = &coordsB[static_cast<size_t>(i) * d];
                        double psi = 0.0;
                        for (int r = 0; r < R; ++r) {
                            int dot = 0;
                            for (int j = 0; j < d; ++j) dot += ks[r * d + j] * cb[j];
                            psi += cs[r] * std::cos(kscale * dot + phis[r]);
                        }
                        if (psi <= -tau) idxB.push_back(i);
                    }
                }

                int sA = static_cast<int>(idxA.size());
                int sB = static_cast<int>(idxB.size());
                if (sA + sB <= best.best_size) continue;

                std::vector<std::vector<int>> adj(sA);
                for (int i = 0; i < sA; ++i) {
                    const uint8_t* ca = &coordsA[static_cast<size_t>(idxA[i]) * d];
                    for (int j = 0; j < sB; ++j) {
                        if (lee_adj_arr(ca, &coordsB[static_cast<size_t>(idxB[j]) * d], d)) {
                            adj[i].push_back(j);
                        }
                    }
                }

                auto mis = exact_bipartite_mis(sA, sB, adj);
                if (mis.mis_size > best.best_size) {
                    best.best_size = mis.mis_size;
                    best.inner_count = static_cast<int>(mis.keepA.size());
                    best.outer_count = static_cast<int>(mis.keepB.size());
                    best.best_tau = (tau < -1e8) ? 0.0 : tau;
                    best.best_pts.clear();
                    best.best_pts.reserve(mis.mis_size);
                    for (int ia : mis.keepA) best.best_pts.push_back(baseA[idxA[ia]]);
                    for (int ib : mis.keepB) best.best_pts.push_back(baseB[idxB[ib]]);
                }
            }
        }
        thread_res[tid] = std::move(best);
    }

    HorseshoeResult global_best = thread_res[0];
    for (int tid = 1; tid < nthreads; ++tid) {
        if (thread_res[tid].best_size > global_best.best_size) {
            global_best = thread_res[tid];
        }
    }
    return global_best;
}

// ============================================================================
// Fast Discrete Conflict Polisher on Z_7^d (d <= 7) + Z_d Polygonal Orbit Mode
// ============================================================================
struct FastGridPolisher {
    int d;
    int N;
    int pow7[8];

    explicit FastGridPolisher(int d_) : d(d_), N(pow7_int(d_)) {
        pow7[0] = 1;
        for (int j = 1; j <= d; ++j) pow7[j] = pow7[j - 1] * 7;
    }

    inline void update_neighbors(int v, int delta, std::vector<uint16_t>& deg_S) const {
        int c[7];
        int tmp = v;
        for (int j = d - 1; j >= 0; --j) {
            c[j] = tmp % 7;
            tmp /= 7;
        }
        int opts[7][3] = {};
        for (int j = 0; j < d; ++j) {
            int cj = c[j];
            opts[j][0] = (cj == 0 ? 6 : cj - 1);
            opts[j][1] = cj;
            opts[j][2] = (cj == 6 ? 0 : cj + 1);
        }
        auto rec = [&](auto&& self, int dim, int acc) -> void {
            if (dim == d) {
                deg_S[acc] = static_cast<uint16_t>(static_cast<int>(deg_S[acc]) + delta);
                return;
            }
            int next_acc = acc * 7;
            self(self, dim + 1, next_acc + opts[dim][0]);
            self(self, dim + 1, next_acc + opts[dim][1]);
            self(self, dim + 1, next_acc + opts[dim][2]);
        };
        rec(rec, 0, 0);
    }

    inline void collect_neighbors_with_deg(int v, uint16_t target_deg, const std::vector<uint16_t>& deg_S, std::vector<int>& out) const {
        int c[7];
        int tmp = v;
        for (int j = d - 1; j >= 0; --j) {
            c[j] = tmp % 7;
            tmp /= 7;
        }
        int opts[7][3] = {};
        for (int j = 0; j < d; ++j) {
            int cj = c[j];
            opts[j][0] = (cj == 0 ? 6 : cj - 1);
            opts[j][1] = cj;
            opts[j][2] = (cj == 6 ? 0 : cj + 1);
        }
        auto rec = [&](auto&& self, int dim, int acc) -> void {
            if (dim == d) {
                if (deg_S[acc] == target_deg) out.push_back(acc);
                return;
            }
            int next_acc = acc * 7;
            self(self, dim + 1, next_acc + opts[dim][0]);
            self(self, dim + 1, next_acc + opts[dim][1]);
            self(self, dim + 1, next_acc + opts[dim][2]);
        };
        rec(rec, 0, 0);
    }

    // Saturn Polygonal Z_d-symmetric orbit search (Pentagon Z_5, Hexagon Z_6, Septagon Z_7)
    std::vector<int> polish_zd_symmetric(int target_M, double time_sec, uint64_t seed) const {
        auto t0 = std::chrono::steady_clock::now();
        // Build cyclic shift orbits under Z_d
        std::vector<int> orb_id(N, -1);
        std::vector<std::vector<int>> orbits;
        orbits.reserve(N / d + 10);

        uint8_t cx[7], cy[7];
        for (int v = 0; v < N; ++v) {
            if (orb_id[v] != -1) continue;
            decode_z7(v, cx, d);
            std::vector<int> members;
            bool self_conflict = false;
            for (int sh = 0; sh < d; ++sh) {
                for (int j = 0; j < d; ++j) cy[j] = cx[(j + sh) % d];
                int u = encode_z7(cy, d);
                if (std::find(members.begin(), members.end(), u) == members.end()) {
                    for (int m : members) {
                        uint8_t cm[7];
                        decode_z7(m, cm, d);
                        if (lee_adj_arr(cm, cy, d)) { self_conflict = true; break; }
                    }
                    members.push_back(u);
                }
            }
            int oid = static_cast<int>(orbits.size());
            for (int u : members) orb_id[u] = self_conflict ? -2 : oid;
            if (!self_conflict) orbits.push_back(std::move(members));
        }

        int n_orb = static_cast<int>(orbits.size());
        int nthreads = 16;
        std::vector<std::vector<int>> thread_best(nthreads);
        std::atomic<bool> stop_flag{false};

        #pragma omp parallel for num_threads(nthreads) schedule(static, 1)
        for (int tid = 0; tid < nthreads; ++tid) {
            XorShift64 rng(seed + 8000003ULL * (tid + 1));
            std::vector<uint16_t> deg_S(N, 0);
            std::vector<int> sel_orbs, best_orbs;
            int cur_pts = 0, best_pts = 0;

            auto can_add_orb = [&](int oid) -> bool {
                for (int v : orbits[oid]) if (deg_S[v] != 0) return false;
                return true;
            };
            auto add_orb = [&](int oid) {
                sel_orbs.push_back(oid);
                cur_pts += static_cast<int>(orbits[oid].size());
                for (int v : orbits[oid]) update_neighbors(v, +1, deg_S);
            };
            auto rem_orb_idx = [&](int idx) {
                int oid = sel_orbs[idx];
                sel_orbs[idx] = sel_orbs.back();
                sel_orbs.pop_back();
                cur_pts -= static_cast<int>(orbits[oid].size());
                for (int v : orbits[oid]) update_neighbors(v, -1, deg_S);
            };

            std::vector<int> ord(n_orb);
            std::iota(ord.begin(), ord.end(), 0);
            for (int i = n_orb - 1; i > 0; --i) std::swap(ord[i], ord[rng.randint(i + 1)]);
            for (int oid : ord) if (can_add_orb(oid)) add_orb(oid);
            best_orbs = sel_orbs;
            best_pts = cur_pts;

            std::vector<int> free_v, cand_orbs;
            free_v.reserve(512);
            cand_orbs.reserve(256);

            int no_imp = 0;
            for (int iter = 0; !stop_flag.load(std::memory_order_relaxed); ++iter) {
                if ((iter & 127) == 0) {
                    if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= time_sec) break;
                }
                if (sel_orbs.empty()) break;
                int idx = rng.randint(static_cast<int>(sel_orbs.size()));
                int oid = sel_orbs[idx];
                rem_orb_idx(idx);

                free_v.clear();
                collect_neighbors_with_deg(orbits[oid][0], 0, deg_S, free_v);
                cand_orbs.clear();
                for (int v : free_v) {
                    int co = orb_id[v];
                    if (co >= 0 && can_add_orb(co)) cand_orbs.push_back(co);
                }
                std::sort(cand_orbs.begin(), cand_orbs.end());
                cand_orbs.erase(std::unique(cand_orbs.begin(), cand_orbs.end()), cand_orbs.end());

                if (cand_orbs.size() <= 1) {
                    add_orb(oid);
                    no_imp++;
                } else {
                    for (int i = static_cast<int>(cand_orbs.size()) - 1; i > 0; --i)
                        std::swap(cand_orbs[i], cand_orbs[rng.randint(i + 1)]);
                    int added = 0;
                    int prev_pts = cur_pts + static_cast<int>(orbits[oid].size());
                    for (int co : cand_orbs) {
                        if (can_add_orb(co)) { add_orb(co); added++; }
                    }
                    if (cur_pts > prev_pts) {
                        no_imp = 0;
                        if (cur_pts > best_pts) {
                            best_pts = cur_pts;
                            best_orbs = sel_orbs;
                            if (best_pts >= target_M) {
                                stop_flag.store(true, std::memory_order_relaxed);
                                break;
                            }
                        }
                    } else if (cur_pts == prev_pts) {
                        no_imp++;
                    } else {
                        // Revert if weight dropped (e.g. orbit size 1 vs d)
                        for (int k = 0; k < added; ++k) rem_orb_idx(static_cast<int>(sel_orbs.size()) - 1);
                        add_orb(oid);
                        no_imp++;
                    }
                }

                if (no_imp >= 1200) {
                    no_imp = 0;
                    if (cur_pts + d * 2 < best_pts || rng.uniform() < 0.25) {
                        while (!sel_orbs.empty()) rem_orb_idx(static_cast<int>(sel_orbs.size()) - 1);
                        for (int bo : best_orbs) add_orb(bo);
                    }
                    int k = 2 + rng.randint(4);
                    std::vector<int> kicked;
                    for (int i = 0; i < k && !sel_orbs.empty(); ++i) {
                        int ridx = rng.randint(static_cast<int>(sel_orbs.size()));
                        kicked.push_back(sel_orbs[ridx]);
                        rem_orb_idx(ridx);
                    }
                    free_v.clear();
                    for (int ko : kicked) collect_neighbors_with_deg(orbits[ko][0], 0, deg_S, free_v);
                    cand_orbs.clear();
                    for (int v : free_v) {
                        int co = orb_id[v];
                        if (co >= 0 && can_add_orb(co)) cand_orbs.push_back(co);
                    }
                    std::sort(cand_orbs.begin(), cand_orbs.end());
                    cand_orbs.erase(std::unique(cand_orbs.begin(), cand_orbs.end()), cand_orbs.end());
                    for (int i = static_cast<int>(cand_orbs.size()) - 1; i > 0; --i)
                        std::swap(cand_orbs[i], cand_orbs[rng.randint(i + 1)]);
                    for (int co : cand_orbs) if (can_add_orb(co)) add_orb(co);
                    if (cur_pts > best_pts) {
                        best_pts = cur_pts;
                        best_orbs = sel_orbs;
                        if (best_pts >= target_M) {
                            stop_flag.store(true, std::memory_order_relaxed);
                            break;
                        }
                    }
                }
            }

            std::vector<int> pts;
            pts.reserve(best_pts);
            for (int bo : best_orbs) {
                for (int v : orbits[bo]) pts.push_back(v);
            }
            thread_best[tid] = std::move(pts);
        }

        std::vector<int> gbest;
        for (int tid = 0; tid < nthreads; ++tid) {
            if (thread_best[tid].size() > gbest.size()) gbest = std::move(thread_best[tid]);
        }
        return gbest;
    }

    std::vector<int> polish_single(
        const std::vector<int>& seed_pts,
        int target_M,
        double time_sec,
        uint64_t seed,
        std::atomic<bool>& stop_flag
    ) const {
        auto t0 = std::chrono::steady_clock::now();
        XorShift64 rng(seed);

        std::vector<uint8_t> in_S(N, 0);
        std::vector<uint16_t> deg_S(N, 0);
        std::vector<int> S;
        S.reserve(seed_pts.size() + 128);

        auto add_v = [&](int v) {
            in_S[v] = 1;
            S.push_back(v);
            update_neighbors(v, +1, deg_S);
        };
        auto rem_idx = [&](int idx) {
            int v = S[idx];
            in_S[v] = 0;
            S[idx] = S.back();
            S.pop_back();
            update_neighbors(v, -1, deg_S);
        };

        for (int v : seed_pts) {
            if (v >= 0 && v < N && deg_S[v] == 0) add_v(v);
        }
        std::vector<int> order(N);
        std::iota(order.begin(), order.end(), 0);
        for (int i = N - 1; i > 0; --i) std::swap(order[i], order[rng.randint(i + 1)]);
        for (int v : order) if (deg_S[v] == 0) add_v(v);

        std::vector<int> best_S = S;
        if (static_cast<int>(best_S.size()) >= target_M) {
            stop_flag.store(true, std::memory_order_relaxed);
            return best_S;
        }

        std::vector<int> free_cands;
        free_cands.reserve(512);
        std::vector<int> removed_buf;
        removed_buf.reserve(16);

        int no_improve = 0;
        int iter = 0;
        while (!stop_flag.load(std::memory_order_relaxed)) {
            if ((iter & 127) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= time_sec) break;
            }
            iter++;

            int idx = rng.randint(static_cast<int>(S.size()));
            int u = S[idx];
            rem_idx(idx);

            free_cands.clear();
            collect_neighbors_with_deg(u, 0, deg_S, free_cands);

            if (free_cands.size() <= 1) {
                add_v(u);
                no_improve++;
            } else {
                int best_a = -1, best_b = -1;
                int fc_n = static_cast<int>(free_cands.size());
                for (int i = fc_n - 1; i > 0; --i) std::swap(free_cands[i], free_cands[rng.randint(i + 1)]);

                uint8_t ca[7], cb[7];
                for (int i = 0; i < fc_n && best_a == -1; ++i) {
                    decode_z7(free_cands[i], ca, d);
                    for (int j = i + 1; j < fc_n; ++j) {
                        decode_z7(free_cands[j], cb, d);
                        if (!lee_adj_arr(ca, cb, d)) {
                            best_a = free_cands[i];
                            best_b = free_cands[j];
                            break;
                        }
                    }
                }

                if (best_a != -1) {
                    add_v(best_a);
                    add_v(best_b);
                    for (int w : free_cands) if (deg_S[w] == 0) add_v(w);
                    no_improve = 0;
                    if (S.size() > best_S.size()) {
                        best_S = S;
                        if (static_cast<int>(best_S.size()) >= target_M) {
                            stop_flag.store(true, std::memory_order_relaxed);
                            return best_S;
                        }
                    }
                } else {
                    int chosen = u;
                    for (int w : free_cands) if (w != u) { chosen = w; break; }
                    add_v(chosen);
                    no_improve++;
                }
            }

            int kick_thresh = (d <= 5) ? 3000 : (d == 6 ? 1200 : 500);
            if (no_improve >= kick_thresh) {
                no_improve = 0;
                if (S.size() + 3 < best_S.size() || rng.uniform() < 0.35) {
                    for (int v : S) {
                        in_S[v] = 0;
                        update_neighbors(v, -1, deg_S);
                    }
                    S.clear();
                    for (int v : best_S) add_v(v);
                }

                int k = 3 + rng.randint(5);
                int center = S[rng.randint(static_cast<int>(S.size()))];
                uint8_t cc[7], cv[7];
                decode_z7(center, cc, d);

                std::vector<std::pair<int, int>> dists;
                dists.reserve(S.size());
                for (int i = 0; i < static_cast<int>(S.size()); ++i) {
                    decode_z7(S[i], cv, d);
                    int l1 = 0;
                    for (int j = 0; j < d; ++j) {
                        int df = std::abs(int(cc[j]) - int(cv[j]));
                        l1 += std::min(df, 7 - df);
                    }
                    dists.push_back({l1, S[i]});
                }
                std::nth_element(dists.begin(), dists.begin() + std::min(k, static_cast<int>(dists.size())), dists.end());
                removed_buf.clear();
                for (int i = 0; i < std::min(k, static_cast<int>(dists.size())); ++i) {
                    removed_buf.push_back(dists[i].second);
                }
                for (int rv : removed_buf) {
                    for (int i = 0; i < static_cast<int>(S.size()); ++i) {
                        if (S[i] == rv) { rem_idx(i); break; }
                    }
                }
                free_cands.clear();
                for (int rv : removed_buf) collect_neighbors_with_deg(rv, 0, deg_S, free_cands);
                std::sort(free_cands.begin(), free_cands.end());
                free_cands.erase(std::unique(free_cands.begin(), free_cands.end()), free_cands.end());
                for (int i = static_cast<int>(free_cands.size()) - 1; i > 0; --i)
                    std::swap(free_cands[i], free_cands[rng.randint(i + 1)]);
                for (int w : free_cands) if (deg_S[w] == 0) add_v(w);
                if (S.size() > best_S.size()) {
                    best_S = S;
                    if (static_cast<int>(best_S.size()) >= target_M) {
                        stop_flag.store(true, std::memory_order_relaxed);
                        return best_S;
                    }
                }
            }
        }
        return best_S;
    }

    std::vector<int> polish_parallel(
        const std::vector<std::vector<int>>& seeds,
        int target_M,
        double time_sec,
        uint64_t seed
    ) const {
        int nthreads = 16;
        std::vector<std::vector<int>> res(nthreads);
        std::atomic<bool> stop_flag{false};

        #pragma omp parallel for num_threads(nthreads) schedule(static, 1)
        for (int tid = 0; tid < nthreads; ++tid) {
            const auto& sp = seeds.empty() ? std::vector<int>{} : seeds[tid % seeds.size()];
            res[tid] = polish_single(sp, target_M, time_sec, seed + 4000003ULL * (tid + 1), stop_flag);
        }
        std::vector<int> best;
        for (int tid = 0; tid < nthreads; ++tid) {
            if (res[tid].size() > best.size()) best = std::move(res[tid]);
        }
        return best;
    }
};

// ============================================================================
// Strong product helper for seeding d=6 (33x33=1089) and d=7 (10x367=3670)
// ============================================================================
std::vector<int> strong_product_pts(const std::vector<int>& A, int dA, const std::vector<int>& B, int dB) {
    (void)dA;
    int pB = pow7_int(dB);
    std::vector<int> out;
    out.reserve(A.size() * B.size());
    for (int a : A) {
        int base = a * pB;
        for (int b : B) out.push_back(base + b);
    }
    return out;
}

std::vector<int> load_witness_ints(const std::string& path) {
    std::ifstream f(path);
    std::string content((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    size_t pos = content.find('[');
    size_t end = content.find(']', pos);
    std::vector<int> pts;
    if (pos != std::string::npos && end != std::string::npos) {
        std::string arr = content.substr(pos + 1, end - pos - 1);
        std::stringstream ss(arr);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (!tok.empty()) pts.push_back(std::stoi(tok));
        }
    }
    return pts;
}

// ============================================================================
// Engine 3: 10D Counter-Propagating 2-Flank Horseshoe Coupling
// ============================================================================
struct PocketResult {
    int total_10d;
    int base_prod;
    int rA_size;
    int rB_size;
    int fA_size;
    int fB_size;
    int W_size;
    int bonus;
    std::vector<int> A0;
    std::vector<int> RA;
    std::vector<int> B0;
    std::vector<int> RB;
    std::vector<std::pair<int, int>> W_pairs;
};

std::vector<std::pair<int, int>> solve_product_mis(
    const std::vector<int>& FA,
    const std::vector<int>& FB,
    double time_sec,
    uint64_t seed
) {
    int nA = static_cast<int>(FA.size());
    int nB = static_cast<int>(FB.size());
    int nV = nA * nB;
    if (nV == 0) return {};

    std::vector<uint8_t> cA(nA * 5), cB(nB * 5);
    for (int i = 0; i < nA; ++i) decode_z7(FA[i], &cA[i * 5], 5);
    for (int i = 0; i < nB; ++i) decode_z7(FB[i], &cB[i * 5], 5);

    std::vector<std::vector<int>> adjA(nA), adjB(nB);
    for (int i = 0; i < nA; ++i) {
        for (int j = 0; j < nA; ++j) {
            if (lee_adj_arr(&cA[i * 5], &cA[j * 5], 5)) adjA[i].push_back(j);
        }
    }
    for (int i = 0; i < nB; ++i) {
        for (int j = 0; j < nB; ++j) {
            if (lee_adj_arr(&cB[i * 5], &cB[j * 5], 5)) adjB[i].push_back(j);
        }
    }

    auto t0 = std::chrono::steady_clock::now();
    XorShift64 rng(seed);
    std::vector<uint16_t> deg_S(nV, 0);
    std::vector<int> S, best_S;
    S.reserve(nV / 4 + 16);

    auto upd = [&](int u, int delta) {
        int a = u / nB, b = u % nB;
        for (int na : adjA[a]) {
            int base = na * nB;
            for (int nb : adjB[b]) {
                deg_S[base + nb] = static_cast<uint16_t>(static_cast<int>(deg_S[base + nb]) + delta);
            }
        }
    };
    auto add_u = [&](int u) { S.push_back(u); upd(u, +1); };
    auto rem_idx = [&](int idx) { int u = S[idx]; S[idx] = S.back(); S.pop_back(); upd(u, -1); };

    std::vector<int> ord(nV);
    std::iota(ord.begin(), ord.end(), 0);
    for (int i = nV - 1; i > 0; --i) std::swap(ord[i], ord[rng.randint(i + 1)]);
    for (int u : ord) if (deg_S[u] == 0) add_u(u);
    best_S = S;

    std::vector<int> cands;
    cands.reserve(256);
    int no_imp = 0;
    for (int iter = 0; ; ++iter) {
        if ((iter & 255) == 0) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= time_sec) break;
        }
        if (S.empty()) break;
        int idx = rng.randint(static_cast<int>(S.size()));
        int u = S[idx];
        int ua = u / nB, ub = u % nB;
        rem_idx(idx);

        cands.clear();
        for (int na : adjA[ua]) {
            int base = na * nB;
            for (int nb : adjB[ub]) {
                int w = base + nb;
                if (deg_S[w] == 0) cands.push_back(w);
            }
        }

        if (cands.size() <= 1) {
            add_u(u);
            no_imp++;
        } else {
            int cn = static_cast<int>(cands.size());
            for (int i = cn - 1; i > 0; --i) std::swap(cands[i], cands[rng.randint(i + 1)]);
            int ba = -1, bb = -1;
            for (int i = 0; i < cn && ba == -1; ++i) {
                int a1 = cands[i] / nB, b1 = cands[i] % nB;
                for (int j = i + 1; j < cn; ++j) {
                    int a2 = cands[j] / nB, b2 = cands[j] % nB;
                    bool adj_a = lee_adj_arr(&cA[a1 * 5], &cA[a2 * 5], 5);
                    bool adj_b = lee_adj_arr(&cB[b1 * 5], &cB[b2 * 5], 5);
                    if (!(adj_a && adj_b)) {
                        ba = cands[i];
                        bb = cands[j];
                        break;
                    }
                }
            }
            if (ba != -1) {
                add_u(ba);
                add_u(bb);
                for (int w : cands) if (deg_S[w] == 0) add_u(w);
                no_imp = 0;
                if (S.size() > best_S.size()) best_S = S;
            } else {
                int ch = u;
                for (int w : cands) if (w != u) { ch = w; break; }
                add_u(ch);
                no_imp++;
            }
        }

        if (no_imp >= 2000) {
            no_imp = 0;
            int k = std::min(3, static_cast<int>(S.size()));
            for (int i = 0; i < k; ++i) rem_idx(rng.randint(static_cast<int>(S.size())));
            for (int i = nV - 1; i > 0; --i) std::swap(ord[i], ord[rng.randint(i + 1)]);
            for (int w : ord) if (deg_S[w] == 0) add_u(w);
            if (S.size() > best_S.size()) best_S = S;
        }
    }

    std::vector<std::pair<int, int>> out;
    out.reserve(best_S.size());
    for (int u : best_S) out.push_back({FA[u / nB], FB[u % nB]});
    return out;
}

PocketResult run_strike10_horseshoe(
    const std::vector<int>& A5,
    double time_sec,
    uint64_t seed
) {
    auto t0 = std::chrono::steady_clock::now();
    int n5 = static_cast<int>(A5.size());
    int N5 = pow7_int(5);
    FastGridPolisher gp5(5);

    std::vector<uint16_t> base_deg(N5, 0);
    for (int v : A5) gp5.update_neighbors(v, +1, base_deg);

    int nthreads = 16;
    std::vector<PocketResult> thread_res(nthreads);

    #pragma omp parallel for num_threads(nthreads) schedule(static, 1)
    for (int tid = 0; tid < nthreads; ++tid) {
        XorShift64 rng(seed + 5000003ULL * (tid + 1));
        PocketResult best;
        best.base_prod = n5 * n5;
        best.total_10d = n5 * n5;
        best.rA_size = 0;
        best.rB_size = 0;
        best.fA_size = 0;
        best.fB_size = 0;
        best.W_size = 0;
        best.bonus = 0;

        while (true) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (el >= time_sec) break;

            int r_target = 6 + rng.randint(45);
            std::vector<int> RA, A0;
            RA.reserve(r_target);
            A0.reserve(n5);

            if (rng.uniform() < 0.5) {
                constexpr int R = 2;
                int ks[R][5];
                double cs[R], phis[R];
                for (int r = 0; r < R; ++r) {
                    cs[r] = rng.uniform(-1.0, 1.0);
                    phis[r] = rng.uniform(0.0, TWO_PI);
                    for (int j = 0; j < 5; ++j) ks[r][j] = rng.randint(5) - 2;
                }
                std::vector<std::pair<double, int>> scored;
                scored.reserve(n5);
                uint8_t cx[5];
                for (int v : A5) {
                    decode_z7(v, cx, 5);
                    double psi = 0.0;
                    for (int r = 0; r < R; ++r) {
                        int dot = 0;
                        for (int j = 0; j < 5; ++j) dot += ks[r][j] * cx[j];
                        psi += cs[r] * std::cos((TWO_PI / 7.0) * dot + phis[r]);
                    }
                    scored.push_back({psi, v});
                }
                std::nth_element(scored.begin(), scored.begin() + r_target, scored.end());
                for (int i = 0; i < r_target; ++i) RA.push_back(scored[i].second);
                for (int i = r_target; i < n5; ++i) A0.push_back(scored[i].second);
            } else {
                int center = A5[rng.randint(n5)];
                uint8_t cc[5], cx[5];
                decode_z7(center, cc, 5);
                std::vector<std::pair<int, int>> scored;
                scored.reserve(n5);
                for (int v : A5) {
                    decode_z7(v, cx, 5);
                    int l1 = 0;
                    for (int j = 0; j < 5; ++j) {
                        int df = std::abs(int(cc[j]) - int(cx[j]));
                        l1 += std::min(df, 7 - df);
                    }
                    scored.push_back({l1 * 16 + rng.randint(16), v});
                }
                std::nth_element(scored.begin(), scored.begin() + r_target, scored.end());
                for (int i = 0; i < r_target; ++i) RA.push_back(scored[i].second);
                for (int i = r_target; i < n5; ++i) A0.push_back(scored[i].second);
            }

            std::vector<uint16_t> deg_A0 = base_deg;
            for (int v : RA) gp5.update_neighbors(v, -1, deg_A0);
            std::vector<int> FA;
            for (int v = 0; v < N5; ++v) if (deg_A0[v] == 0) FA.push_back(v);

            if (static_cast<int>(FA.size()) <= r_target + 2 || static_cast<int>(FA.size()) > 180) continue;

            double sub_time = std::min(0.6, std::max(0.05, (time_sec - el) * 0.1));
            auto W = solve_product_mis(FA, FA, sub_time, rng.next());
            int bonus = static_cast<int>(W.size()) - r_target * r_target;
            int total = n5 * n5 + bonus;
            if (total > best.total_10d) {
                best.total_10d = total;
                best.rA_size = r_target;
                best.rB_size = r_target;
                best.fA_size = static_cast<int>(FA.size());
                best.fB_size = static_cast<int>(FA.size());
                best.W_size = static_cast<int>(W.size());
                best.bonus = bonus;
                best.A0 = A0;
                best.RA = RA;
                best.B0 = A0;
                best.RB = RA;
                best.W_pairs = std::move(W);
            }
        }
        thread_res[tid] = std::move(best);
    }

    PocketResult global_best = thread_res[0];
    for (int tid = 1; tid < nthreads; ++tid) {
        if (thread_res[tid].total_10d > global_best.total_10d) {
            global_best = std::move(thread_res[tid]);
        }
    }
    return global_best;
}

// ============================================================================
// JSON Output Helpers
// ============================================================================
void write_witness_json(const std::string& path, int d, const std::vector<int>& pts) {
    std::ofstream f(path);
    f << "{\n";
    f << "  \"d\": " << d << ",\n";
    f << "  \"cardinality\": " << pts.size() << ",\n";
    f << "  \"vertices_int\": [";
    for (size_t i = 0; i < pts.size(); ++i) {
        if (i) f << ",";
        f << pts[i];
    }
    f << "]\n}\n";
}

void write_pocket10_json(const std::string& path, const PocketResult& pr) {
    std::ofstream f(path);
    f << "{\n";
    f << "  \"d\": 10,\n";
    f << "  \"base_prod\": " << pr.base_prod << ",\n";
    f << "  \"total_10d\": " << pr.total_10d << ",\n";
    f << "  \"bonus\": " << pr.bonus << ",\n";
    f << "  \"rA_size\": " << pr.rA_size << ",\n";
    f << "  \"fA_size\": " << pr.fA_size << ",\n";
    f << "  \"W_size\": " << pr.W_size << ",\n";
    auto dump_vec = [&](const char* name, const std::vector<int>& v, bool comma) {
        f << "  \"" << name << "\": [";
        for (size_t i = 0; i < v.size(); ++i) { if (i) f << ","; f << v[i]; }
        f << "]" << (comma ? ",\n" : "\n");
    };
    dump_vec("A0", pr.A0, true);
    dump_vec("RA", pr.RA, true);
    dump_vec("B0", pr.B0, true);
    dump_vec("RB", pr.RB, true);
    f << "  \"W_pairs\": [";
    for (size_t i = 0; i < pr.W_pairs.size(); ++i) {
        if (i) f << ",";
        f << "[" << pr.W_pairs[i].first << "," << pr.W_pairs[i].second << "]";
    }
    f << "]\n}\n";
}

// ============================================================================
// Main CLI
// ============================================================================
int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: saturn_vstate_flow <mode> [args...]\n";
        return 1;
    }
    std::string mode = argv[1];
    omp_set_num_threads(16);

    if (mode == "calibrate") {
        std::string out_json = (argc >= 3) ? argv[2] : "calibrate_out.json";
        std::string wit_dir = (argc >= 4) ? argv[3] : ".";
        std::ofstream jf(out_json);
        jf << std::fixed << std::setprecision(8);
        jf << "{\n  \"calibration\": {\n";

        struct CalTarget { int d; int flat_M; int target_M; double t_vs; double t_eu; double t_hs; double t_zd; double t_pol; };
        std::vector<CalTarget> targets = {
            {2, 10, 10, 0.8, 0.8, 0.4, 0.4, 0.8},
            {3, 33, 33, 1.5, 1.5, 0.8, 0.8, 1.5},
            {4, 105, 108, 3.0, 3.0, 1.5, 1.5, 3.0},
            {5, 343, 367, 4.0, 4.0, 2.0, 4.0, 4.0}
        };

        for (size_t ti = 0; ti < targets.size(); ++ti) {
            const auto& ct = targets[ti];
            std::cout << "[CAL] d=" << ct.d << " target=" << ct.target_M << std::endl;

            auto flat_base = run_vstate_search(ct.d, ct.flat_M, 0, true, ct.t_vs * 0.4, 101 + ct.d);
            auto flat_tgt  = run_vstate_search(ct.d, ct.target_M, 0, true, ct.t_vs * 0.4, 201 + ct.d);
            auto vs_tgt    = run_vstate_search(ct.d, ct.target_M, 3, false, ct.t_vs, 301 + ct.d);
            auto eu_tgt    = run_euler_shear_search(ct.d, ct.target_M, 4, ct.t_eu, 401 + ct.d);

            FastGridPolisher gp(ct.d);
            auto zd_sym = gp.polish_zd_symmetric(ct.target_M, ct.t_zd, 451 + ct.d);

            std::vector<int> best_seed = vs_tgt.mis_pts;
            if (eu_tgt.mis_size > static_cast<int>(best_seed.size())) best_seed = eu_tgt.mis_pts;
            if (zd_sym.size() > best_seed.size()) best_seed = zd_sym;

            auto hs = run_horseshoe_2flank(ct.d, best_seed, ct.t_hs, 501 + ct.d);
            std::vector<std::vector<int>> seeds = {vs_tgt.mis_pts, eu_tgt.mis_pts, zd_sym, hs.best_pts};
            auto polished = gp.polish_parallel(seeds, ct.target_M, ct.t_pol, 601 + ct.d);
            if (zd_sym.size() > polished.size()) polished = zd_sym;
            if (hs.best_size > static_cast<int>(polished.size())) polished = hs.best_pts;

            write_witness_json(wit_dir + "/cal_d" + std::to_string(ct.d) + ".json", ct.d, polished);

            std::cout << "  flat(" << ct.flat_M << "): e=" << flat_base.best_edges << " mis=" << flat_base.mis_size
                      << " | flat(" << ct.target_M << "): e=" << flat_tgt.best_edges << " mis=" << flat_tgt.mis_size
                      << " | vstate(" << ct.target_M << "): e=" << vs_tgt.best_edges << " mis=" << vs_tgt.mis_size << " m=" << vs_tgt.m_fund
                      << " | euler(" << ct.target_M << "): e=" << eu_tgt.best_edges << " mis=" << eu_tgt.mis_size << " div=" << eu_tgt.max_div_err
                      << " | Z_" << ct.d << "_sym: " << zd_sym.size()
                      << " | horseshoe: " << hs.best_size
                      << " | polished: " << polished.size() << std::endl;

            jf << "    \"d" << ct.d << "\": {\n";
            jf << "      \"d\": " << ct.d << ",\n";
            jf << "      \"flat_M\": " << ct.flat_M << ",\n";
            jf << "      \"target_M\": " << ct.target_M << ",\n";
            jf << "      \"flat_at_flat_M_edges\": " << flat_base.best_edges << ",\n";
            jf << "      \"flat_at_flat_M_mis\": " << flat_base.mis_size << ",\n";
            jf << "      \"flat_at_target_M_edges\": " << flat_tgt.best_edges << ",\n";
            jf << "      \"flat_at_target_M_mis\": " << flat_tgt.mis_size << ",\n";
            jf << "      \"vstate_edges\": " << vs_tgt.best_edges << ",\n";
            jf << "      \"vstate_mis\": " << vs_tgt.mis_size << ",\n";
            jf << "      \"vstate_m_fund\": " << vs_tgt.m_fund << ",\n";
            jf << "      \"euler_edges\": " << eu_tgt.best_edges << ",\n";
            jf << "      \"euler_mis\": " << eu_tgt.mis_size << ",\n";
            jf << "      \"euler_max_div_err\": " << eu_tgt.max_div_err << ",\n";
            jf << "      \"zd_polygonal_sym_size\": " << zd_sym.size() << ",\n";
            jf << "      \"horseshoe_size\": " << hs.best_size << ",\n";
            jf << "      \"horseshoe_inner\": " << hs.inner_count << ",\n";
            jf << "      \"horseshoe_outer\": " << hs.outer_count << ",\n";
            jf << "      \"polished_size\": " << polished.size() << "\n";
            jf << "    }" << (ti + 1 < targets.size() ? "," : "") << "\n";
        }
        jf << "  }\n}\n";
        return 0;
    }

    if (mode == "strike") {
        // Usage: strike <d> <target_M> <time_sec> <witness_out.json> <summary_out.json> [prod_seedA.json dA prod_seedB.json dB]
        if (argc < 7) {
            std::cerr << "Usage: saturn_vstate_flow strike <d> <target_M> <time_sec> <witness_out.json> <summary_out.json> [seedA dA seedB dB]\n";
            return 1;
        }
        int d = std::atoi(argv[2]);
        int target_M = std::atoi(argv[3]);
        double time_sec = std::atof(argv[4]);
        std::string wit_path = argv[5];
        std::string sum_path = argv[6];

        std::vector<int> prod_seed;
        if (argc >= 11) {
            auto sA = load_witness_ints(argv[7]);
            int dA = std::atoi(argv[8]);
            auto sB = load_witness_ints(argv[9]);
            int dB = std::atoi(argv[10]);
            if (dA + dB == d && !sA.empty() && !sB.empty()) {
                prod_seed = strong_product_pts(sA, dA, sB, dB);
                std::cout << "[STRIKE] Loaded product seed of size " << prod_seed.size() << std::endl;
            }
        }

        auto t_start = std::chrono::steady_clock::now();
        std::cout << "[STRIKE] d=" << d << " target_M=" << target_M << " time_cap=" << time_sec << "s" << std::endl;

        double t_vs = std::min(6.0, time_sec * 0.10);
        double t_eu = std::min(6.0, time_sec * 0.10);
        double t_zd = std::min(12.0, time_sec * 0.16);
        double t_hs = std::min(8.0, time_sec * 0.10);

        auto vs = run_vstate_search(d, target_M, 3, false, t_vs, 1001 + d * 17);
        auto eu = run_euler_shear_search(d, target_M, 4, t_eu, 2001 + d * 17);
        FastGridPolisher gp(d);
        auto zd_sym = gp.polish_zd_symmetric(target_M, t_zd, 2501 + d * 17);

        std::vector<int> best_seed = vs.mis_pts;
        if (eu.mis_size > static_cast<int>(best_seed.size())) best_seed = eu.mis_pts;
        if (zd_sym.size() > best_seed.size()) best_seed = zd_sym;
        if (prod_seed.size() > best_seed.size()) best_seed = prod_seed;

        auto hs = run_horseshoe_2flank(d, best_seed, t_hs, 3001 + d * 17);

        std::vector<std::vector<int>> seeds;
        if (!prod_seed.empty()) seeds.push_back(prod_seed);
        if (!zd_sym.empty()) seeds.push_back(zd_sym);
        if (!hs.best_pts.empty()) seeds.push_back(hs.best_pts);
        if (!vs.mis_pts.empty()) seeds.push_back(vs.mis_pts);
        if (!eu.mis_pts.empty()) seeds.push_back(eu.mis_pts);

        double el1 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        double rem1 = std::max(1.0, (time_sec - el1) * 0.50);
        auto pol1 = gp.polish_parallel(seeds, target_M, rem1, 4001 + d * 17);

        auto hs2 = run_horseshoe_2flank(d, pol1, std::min(5.0, std::max(1.0, (time_sec - el1) * 0.10)), 5001 + d * 17);
        std::vector<std::vector<int>> seeds2 = {pol1, hs2.best_pts};
        double el2 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        double rem2 = std::max(1.0, time_sec - el2 - 0.5);
        auto pol2 = gp.polish_parallel(seeds2, target_M, rem2, 6001 + d * 17);

        std::vector<int> best_pts = pol2;
        if (pol1.size() > best_pts.size()) best_pts = pol1;
        if (hs2.best_size > static_cast<int>(best_pts.size())) best_pts = hs2.best_pts;
        if (zd_sym.size() > best_pts.size()) best_pts = zd_sym;
        if (prod_seed.size() > best_pts.size()) best_pts = prod_seed;

        double total_elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        std::cout << "[STRIKE DONE] d=" << d
                  << " vstate_mis=" << vs.mis_size
                  << " euler_mis=" << eu.mis_size
                  << " zd_sym=" << zd_sym.size()
                  << " prod_seed=" << prod_seed.size()
                  << " hs1=" << hs.best_size
                  << " pol1=" << pol1.size()
                  << " hs2=" << hs2.best_size
                  << " final=" << best_pts.size()
                  << " elapsed=" << total_elapsed << "s" << std::endl;

        write_witness_json(wit_path, d, best_pts);
        std::ofstream sf(sum_path);
        sf << std::fixed << std::setprecision(8);
        sf << "{\n";
        sf << "  \"d\": " << d << ",\n";
        sf << "  \"target_M\": " << target_M << ",\n";
        sf << "  \"vstate_edges\": " << vs.best_edges << ",\n";
        sf << "  \"vstate_mis\": " << vs.mis_size << ",\n";
        sf << "  \"vstate_m_fund\": " << vs.m_fund << ",\n";
        sf << "  \"euler_edges\": " << eu.best_edges << ",\n";
        sf << "  \"euler_mis\": " << eu.mis_size << ",\n";
        sf << "  \"euler_max_div_err\": " << eu.max_div_err << ",\n";
        sf << "  \"zd_polygonal_sym_size\": " << zd_sym.size() << ",\n";
        sf << "  \"prod_seed_size\": " << prod_seed.size() << ",\n";
        sf << "  \"horseshoe1_size\": " << hs.best_size << ",\n";
        sf << "  \"polish1_size\": " << pol1.size() << ",\n";
        sf << "  \"horseshoe2_size\": " << hs2.best_size << ",\n";
        sf << "  \"final_size\": " << best_pts.size() << ",\n";
        sf << "  \"elapsed_sec\": " << total_elapsed << "\n";
        sf << "}\n";
        return 0;
    }

    if (mode == "strike10") {
        if (argc < 5) {
            std::cerr << "Usage: saturn_vstate_flow strike10 <witness5.json> <time_sec> <pocket10_out.json>\n";
            return 1;
        }
        std::string wit5_path = argv[2];
        double time_sec = std::atof(argv[3]);
        std::string out_path = argv[4];

        auto A5 = load_witness_ints(wit5_path);
        std::cout << "[STRIKE10] Loaded 5D crystal of size " << A5.size()
                  << " (base_prod=" << (A5.size() * A5.size()) << "), time_cap=" << time_sec << "s" << std::endl;

        auto t0 = std::chrono::steady_clock::now();
        auto pr = run_strike10_horseshoe(A5, time_sec, 7777777ULL);
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "[STRIKE10 DONE] base_prod=" << pr.base_prod
                  << " rA=" << pr.rA_size << " fA=" << pr.fA_size
                  << " W=" << pr.W_size << " bonus=" << pr.bonus
                  << " total_10d=" << pr.total_10d
                  << " elapsed=" << el << "s" << std::endl;

        write_pocket10_json(out_path, pr);
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
