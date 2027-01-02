// Move 152 Track 1 — Part 1B C++17 Dual-Mode (General U W^T + Symmetric U D U^T)
// Exact-Histogram O(deg + p) Heat-Bath Gibbs + Dynamic Breakout + Joint Basis-Switch + Row-Nullspace Solver
// Supports:
//   - General asymmetric fittings M = U W^T (sym_d_last == 0): supports both unrestricted K_4-clamped
//     and 7-orbit H_7-equivariant blocks (R_mats[s] for F_7 Jordan, F_29 Fourier, F_3/F_2 companion)
//   - Symmetric bilinear fittings M = U D U^T (sym_d_last > 0, D = diag(1,...,1,sym_d_last)):
//     cuts variables in half, captures both quadratic-form isomorphism classes over every odd F_p (d=1 and non-residue g),
//     and eliminates decoupled U!=W spurious basins on entangled graphs like G_min and G_27!
//   - OpenMP multi-restart parallelism (<= 8 threads, < 100 MiB RAM).

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

struct PrimeField {
    int p = 2;
    uint8_t add_t[256][256];
    uint8_t sub_t[256][256];
    uint8_t mul_t[256][256];
    uint8_t inv_t[256];
    uint8_t neg_t[256];

    void init(int prime) {
        p = prime;
        assert(p >= 2 && p <= 251);
        for (int a = 0; a < p; ++a) {
            neg_t[a] = static_cast<uint8_t>((p - a) % p);
            for (int b = 0; b < p; ++b) {
                add_t[a][b] = static_cast<uint8_t>((a + b) % p);
                sub_t[a][b] = static_cast<uint8_t>((a + p - b) % p);
                mul_t[a][b] = static_cast<uint8_t>((a * b) % p);
            }
        }
        inv_t[0] = 0;
        for (int a = 1; a < p; ++a) {
            int found = 0;
            for (int b = 1; b < p; ++b) {
                if ((a * b) % p == 1) { inv_t[a] = static_cast<uint8_t>(b); found = 1; break; }
            }
            assert(found == 1);
        }
    }
};

struct RowEdge {
    int u;
    int v;
    int mat_id;
};

struct Instance {
    int p = 2;
    int N = 0;
    int b = 1;
    int M = 0;
    int r = 1;
    int n_mats = 1;
    std::vector<std::vector<uint8_t>> R_mats;
    std::vector<std::vector<uint8_t>> R_mats_T;
    std::vector<RowEdge> edges;
    std::vector<std::vector<int>> out_edges;
    std::vector<std::vector<int>> in_edges;
    // Undirected deduplicated edges for symmetric mode (all_identity only)
    std::vector<std::pair<int, int>> uedges;
    std::vector<std::vector<std::pair<int, int>>> uadj;
    std::vector<uint8_t> clamped_row;
    std::vector<uint8_t> fixed_zero_U;
    std::vector<uint8_t> fixed_zero_W;
    std::vector<uint8_t> init_U;
    std::vector<uint8_t> init_W;
    bool has_init = false;
    bool all_identity = true;
};

static inline uint8_t dot_fp(const uint8_t* a, const uint8_t* c, int r, const PrimeField& F) {
    uint32_t s = 0;
    for (int i = 0; i < r; ++i) s += static_cast<uint32_t>(a[i]) * c[i];
    return static_cast<uint8_t>(s % F.p);
}

static inline uint8_t dot_fp_D(const uint8_t* a, const uint8_t* c, const uint8_t* D, int r, const PrimeField& F) {
    uint32_t s = 0;
    for (int i = 0; i < r; ++i) s += static_cast<uint32_t>(D[i]) * a[i] * c[i];
    return static_cast<uint8_t>(s % F.p);
}

static Instance load_instance(const std::string& path) {
    std::ifstream fin(path);
    if (!fin) { std::cerr << "Cannot open instance " << path << "\n"; std::exit(1); }
    Instance inst;
    int n_block_edges = 0, has_init = 0;
    fin >> inst.p >> inst.N >> inst.b >> inst.r >> inst.n_mats >> n_block_edges >> has_init;
    inst.M = inst.N * inst.b;
    inst.has_init = (has_init != 0);
    inst.all_identity = (inst.n_mats == 1);

    inst.R_mats.resize(inst.n_mats, std::vector<uint8_t>(inst.r * inst.r));
    inst.R_mats_T.resize(inst.n_mats, std::vector<uint8_t>(inst.r * inst.r));
    for (int m = 0; m < inst.n_mats; ++m) {
        for (int i = 0; i < inst.r; ++i) {
            for (int j = 0; j < inst.r; ++j) {
                int val; fin >> val;
                uint8_t v = static_cast<uint8_t>(val % inst.p);
                inst.R_mats[m][i * inst.r + j] = v;
                inst.R_mats_T[m][j * inst.r + i] = v;
                if (m == 0 && v != (i == j ? 1 : 0)) inst.all_identity = false;
            }
        }
    }

    inst.edges.reserve(static_cast<size_t>(n_block_edges) * inst.b * inst.b + inst.N * inst.b * (inst.b - 1));
    for (int i = 0; i < n_block_edges; ++i) {
        int bu, bv, mid;
        fin >> bu >> bv >> mid;
        for (int cu = 0; cu < inst.b; ++cu) {
            for (int cv = 0; cv < inst.b; ++cv) {
                inst.edges.push_back({bu * inst.b + cu, bv * inst.b + cv, mid});
            }
        }
    }
    if (inst.b > 1) {
        for (int v = 0; v < inst.N; ++v) {
            for (int c1 = 0; c1 < inst.b; ++c1) {
                for (int c2 = 0; c2 < inst.b; ++c2) {
                    if (c1 != c2) inst.edges.push_back({v * inst.b + c1, v * inst.b + c2, 0});
                }
            }
        }
    }

    inst.clamped_row.assign(inst.M, 0);
    for (int v = 0; v < inst.N; ++v) {
        int c; fin >> c;
        for (int cl = 0; cl < inst.b; ++cl) inst.clamped_row[v * inst.b + cl] = static_cast<uint8_t>(c);
    }

    inst.init_U.resize(inst.M * inst.r, 0);
    inst.init_W.resize(inst.M * inst.r, 0);
    for (size_t i = 0; i < inst.init_U.size(); ++i) { int val; fin >> val; inst.init_U[i] = static_cast<uint8_t>(val % inst.p); }
    for (size_t i = 0; i < inst.init_W.size(); ++i) { int val; fin >> val; inst.init_W[i] = static_cast<uint8_t>(val % inst.p); }

    inst.fixed_zero_U.assign(inst.M * inst.r, 0);
    inst.fixed_zero_W.assign(inst.M * inst.r, 0);
    for (const auto& e : inst.edges) {
        if (e.mat_id != 0) continue;
        if (inst.clamped_row[e.v] && !inst.clamped_row[e.u]) {
            int nz = 0, col_idx = -1;
            for (int k = 0; k < inst.r; ++k) if (inst.init_W[e.v * inst.r + k] != 0) { nz++; col_idx = k; }
            if (nz == 1) inst.fixed_zero_U[e.u * inst.r + col_idx] = 1;
        }
        if (inst.clamped_row[e.u] && !inst.clamped_row[e.v]) {
            int nz = 0, col_idx = -1;
            for (int k = 0; k < inst.r; ++k) if (inst.init_U[e.u * inst.r + k] != 0) { nz++; col_idx = k; }
            if (nz == 1) inst.fixed_zero_W[e.v * inst.r + col_idx] = 1;
        }
    }

    inst.out_edges.resize(inst.M);
    inst.in_edges.resize(inst.M);
    for (int ei = 0; ei < static_cast<int>(inst.edges.size()); ++ei) {
        inst.out_edges[inst.edges[ei].u].push_back(ei);
        inst.in_edges[inst.edges[ei].v].push_back(ei);
    }

    if (inst.all_identity) {
        std::vector<std::pair<int, int>> tmp;
        tmp.reserve(inst.edges.size());
        for (const auto& e : inst.edges) {
            if (e.u < e.v) tmp.push_back({e.u, e.v});
            else if (e.v < e.u) tmp.push_back({e.v, e.u});
        }
        std::sort(tmp.begin(), tmp.end());
        tmp.erase(std::unique(tmp.begin(), tmp.end()), tmp.end());
        inst.uedges = std::move(tmp);
        inst.uadj.resize(inst.M);
        for (int ei = 0; ei < static_cast<int>(inst.uedges.size()); ++ei) {
            inst.uadj[inst.uedges[ei].first].push_back({inst.uedges[ei].second, ei});
            inst.uadj[inst.uedges[ei].second].push_back({inst.uedges[ei].first, ei});
        }
    }
    return inst;
}

static int verify_exact(
    const Instance& inst,
    const PrimeField& F,
    const std::vector<uint8_t>& U,
    const std::vector<uint8_t>& W
) {
    const int M = inst.M, r = inst.r;
    for (int row = 0; row < M; ++row) {
        if (dot_fp(&U[row * r], &W[row * r], r, F) == 0) return -1;
    }
    int viol = 0;
    uint8_t tmp[32];
    for (const auto& e : inst.edges) {
        if (e.mat_id == 0) {
            if (dot_fp(&U[e.u * r], &W[e.v * r], r, F) != 0) viol++;
        } else {
            const uint8_t* Rm = inst.R_mats[e.mat_id].data();
            for (int j = 0; j < r; ++j) {
                uint32_t s = 0;
                for (int i = 0; i < r; ++i) s += static_cast<uint32_t>(U[e.u * r + i]) * Rm[i * r + j];
                tmp[j] = static_cast<uint8_t>(s % F.p);
            }
            if (dot_fp(tmp, &W[e.v * r], r, F) != 0) viol++;
        }
    }
    return viol;
}

static void normalize_diag_to_1(const Instance& inst, const PrimeField& F, std::vector<uint8_t>& U, const std::vector<uint8_t>& W) {
    const int M = inst.M, r = inst.r;
    for (int row = 0; row < M; ++row) {
        uint8_t d = dot_fp(&U[row * r], &W[row * r], r, F);
        assert(d != 0);
        if (d != 1) {
            uint8_t iv = F.inv_t[d];
            for (int k = 0; k < r; ++k) U[row * r + k] = F.mul_t[U[row * r + k]][iv];
        }
    }
}

struct WorkerResult {
    bool found = false;
    int best_E = 1000000000; // directed edge violations
    std::vector<uint8_t> best_U;
    std::vector<uint8_t> best_W;
    long long updates = 0;
};

// ---------------- Mode 1: Symmetric M = U D U^T Heat-Bath Gibbs + Breakout + Best-e_c Switch ----------------
static WorkerResult run_sym_gibbs(
    const Instance& inst,
    const PrimeField& F,
    uint8_t d_last,
    uint64_t seed,
    int max_sweeps,
    bool use_warm,
    int warm_kick_verts,
    int sched_id,
    std::atomic<bool>& global_found
) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    const int M = inst.M, r = inst.r, p = F.p;
    const int E_cnt = static_cast<int>(inst.uedges.size());
    std::vector<uint8_t> D(r, 1);
    D[r - 1] = static_cast<uint8_t>(d_last % p);

    std::vector<uint8_t> U(M * r, 0);
    if (use_warm && inst.has_init) {
        U = inst.init_U;
        for (int row = 0; row < M; ++row) {
            if (inst.clamped_row[row]) continue;
            if (dot_fp_D(&U[row * r], &U[row * r], D.data(), r, F) == 0) {
                while (true) {
                    for (int k = 0; k < r; ++k)
                        U[row * r + k] = inst.fixed_zero_U[row * r + k] ? 0 : static_cast<uint8_t>(rng() % p);
                    if (dot_fp_D(&U[row * r], &U[row * r], D.data(), r, F) != 0) break;
                }
            }
        }
        if (warm_kick_verts > 0) {
            std::vector<int> fvs;
            for (int v = 0; v < inst.N; ++v) if (!inst.clamped_row[v * inst.b]) fvs.push_back(v);
            std::shuffle(fvs.begin(), fvs.end(), rng);
            for (int ki = 0; ki < std::min(warm_kick_verts, static_cast<int>(fvs.size())); ++ki) {
                int v = fvs[ki];
                for (int c = 0; c < inst.b; ++c) {
                    int row = v * inst.b + c;
                    while (true) {
                        for (int k = 0; k < r; ++k)
                            U[row * r + k] = inst.fixed_zero_U[row * r + k] ? 0 : static_cast<uint8_t>(rng() % p);
                        if (dot_fp_D(&U[row * r], &U[row * r], D.data(), r, F) != 0) break;
                    }
                }
            }
        }
    } else {
        for (int row = 0; row < M; ++row) {
            if (inst.clamped_row[row]) { std::memcpy(&U[row * r], &inst.init_U[row * r], r); continue; }
            while (true) {
                for (int k = 0; k < r; ++k)
                    U[row * r + k] = inst.fixed_zero_U[row * r + k] ? 0 : static_cast<uint8_t>(rng() % p);
                if (dot_fp_D(&U[row * r], &U[row * r], D.data(), r, F) != 0) break;
            }
        }
    }

    auto make_W = [&](const std::vector<uint8_t>& Uvec) {
        std::vector<uint8_t> Wout(M * r);
        for (int row = 0; row < M; ++row)
            for (int k = 0; k < r; ++k)
                Wout[row * r + k] = F.mul_t[Uvec[row * r + k]][D[k]];
        return Wout;
    };

    std::vector<std::vector<int>> fcols(M);
    std::vector<int> free_rows;
    for (int row = 0; row < M; ++row) {
        if (inst.clamped_row[row]) continue;
        free_rows.push_back(row);
        for (int k = 0; k < r; ++k) if (!inst.fixed_zero_U[row * r + k]) fcols[row].push_back(k);
    }

    std::vector<uint8_t> dv(M), ev(E_cnt);
    std::vector<int> ewt(E_cnt, 1);
    int cur_db = 0, cur_E = 0;
    for (int row = 0; row < M; ++row) { dv[row] = dot_fp_D(&U[row * r], &U[row * r], D.data(), r, F); if (dv[row] == 0) cur_db++; }
    for (int ei = 0; ei < E_cnt; ++ei) { ev[ei] = dot_fp_D(&U[inst.uedges[ei].first * r], &U[inst.uedges[ei].second * r], D.data(), r, F); if (ev[ei] != 0) cur_E++; }

    WorkerResult res;
    res.best_E = (cur_db == 0) ? (2 * cur_E) : 1000000000;
    res.best_U = U;
    res.best_W = make_W(U);
    if (cur_db == 0 && cur_E == 0) {
        res.found = true;
        global_found.store(true, std::memory_order_relaxed);
        return res;
    }

    const double t_scale = 1.0 / std::log(static_cast<double>(p) + 1.0);
    double T_hi = ((sched_id % 3 == 0) ? 1.6 : ((sched_id % 3 == 1) ? 2.4 : 1.1)) * t_scale;
    double T_lo = 0.05 * t_scale;
    const int cyc = std::max(80, max_sweeps / ((sched_id % 2 == 0) ? 2 : 4));
    const int32_t PEN = 3;
    int32_t hist[256];
    double prob[256];
    int stall = 0;

    for (int sw = 0; sw < max_sweeps; ++sw) {
        if ((sw & 15) == 0 && global_found.load(std::memory_order_relaxed)) break;
        double frac = static_cast<double>(sw % cyc) / static_cast<double>(cyc);
        double inv_T = 1.0 / (T_hi * std::pow(T_lo / T_hi, frac));
        std::shuffle(free_rows.begin(), free_rows.end(), rng);

        for (int u : free_rows) {
            const auto& fc = fcols[u];
            if (fc.empty()) continue;
            int n_fc = static_cast<int>(fc.size());
            int sk = static_cast<int>(rng() % n_fc);
            for (int fi = 0; fi < n_fc; ++fi) {
                int k = fc[(sk + fi) % n_fc];
                res.updates++;
                std::memset(hist, 0, sizeof(int32_t) * p);
                int32_t base_d = 0;
                uint8_t dk = D[k];
                for (const auto& [v, ei] : inst.uadj[u]) {
                    uint8_t c = F.mul_t[dk][U[v * r + k]];
                    if (c == 0) continue;
                    int w_e = ewt[ei];
                    uint8_t ov = ev[ei];
                    if (ov == 0) { base_d += w_e; hist[0] -= w_e; }
                    else { uint8_t d0 = F.mul_t[F.neg_t[ov]][F.inv_t[c]]; hist[d0] -= w_e; }
                }
                uint8_t uk = U[u * r + k];
                uint8_t old_dv = dv[u];
                int32_t min_dE = 1000000000;
                for (int d = 0; d < p; ++d) {
                    uint8_t term = F.mul_t[dk][F.add_t[F.mul_t[F.add_t[uk][uk]][d]][F.mul_t[d][d]]];
                    uint8_t ndv = F.add_t[old_dv][term];
                    int32_t dpen = (ndv == 0 ? PEN : 0) - (old_dv == 0 ? PEN : 0);
                    int32_t dE = base_d + hist[d] + dpen;
                    if (dE < min_dE) min_dE = dE;
                }
                double sum_w = 0.0;
                for (int d = 0; d < p; ++d) {
                    uint8_t term = F.mul_t[dk][F.add_t[F.mul_t[F.add_t[uk][uk]][d]][F.mul_t[d][d]]];
                    uint8_t ndv = F.add_t[old_dv][term];
                    int32_t dpen = (ndv == 0 ? PEN : 0) - (old_dv == 0 ? PEN : 0);
                    int32_t diff = (base_d + hist[d] + dpen) - min_dE;
                    double w = (diff == 0) ? 1.0 : ((diff * inv_T > 30.0) ? 0.0 : std::exp(-diff * inv_T));
                    prob[d] = w; sum_w += w;
                }
                double pick = u01(rng) * sum_w, acc = 0.0;
                int cd = 0;
                for (int d = 0; d < p; ++d) { acc += prob[d]; if (pick <= acc) { cd = d; break; } }
                if (cd == 0) continue;
                uint8_t cdu = static_cast<uint8_t>(cd);
                U[u * r + k] = F.add_t[uk][cdu];
                uint8_t term = F.mul_t[dk][F.add_t[F.mul_t[F.add_t[uk][uk]][cdu]][F.mul_t[cdu][cdu]]];
                uint8_t ndv = F.add_t[old_dv][term];
                if (old_dv == 0 && ndv != 0) cur_db--;
                else if (old_dv != 0 && ndv == 0) cur_db++;
                dv[u] = ndv;
                for (const auto& [v, ei] : inst.uadj[u]) {
                    uint8_t c = F.mul_t[dk][U[v * r + k]];
                    if (c == 0) continue;
                    uint8_t ov = ev[ei];
                    uint8_t nv = F.add_t[ov][F.mul_t[cdu][c]];
                    if (ov == 0 && nv != 0) cur_E++;
                    else if (ov != 0 && nv == 0) cur_E--;
                    ev[ei] = nv;
                }
                if (cur_db == 0 && 2 * cur_E < res.best_E) {
                    res.best_E = 2 * cur_E;
                    res.best_U = U;
                    res.best_W = make_W(U);
                    stall = 0;
                    if (cur_E == 0) {
                        res.found = true;
                        global_found.store(true, std::memory_order_relaxed);
                        return res;
                    }
                }
            }

            // Periodic best-e_c basis switch ONLY on odd sched_id so even restarts explore pure entangled subspaces!
            if ((sched_id & 1) == 1 && (sw & 3) == 0) {
                int cur_uW = (dv[u] == 0 ? PEN : 0);
                for (const auto& [v, ei] : inst.uadj[u]) if (ev[ei] != 0) cur_uW += ewt[ei];
                if (cur_uW > 0) {
                    int best_c = -1, best_cW = cur_uW;
                    for (int c : fc) {
                        int cW = 0;
                        for (const auto& [v, ei] : inst.uadj[u]) if (U[v * r + c] != 0) cW += ewt[ei];
                        if (cW < best_cW || (cW == best_cW && (rng() & 3) == 0)) { best_cW = cW; best_c = c; }
                    }
                    if (best_c != -1) {
                        std::memset(&U[u * r], 0, r);
                        U[u * r + best_c] = 1;
                        if (dv[u] == 0) cur_db--;
                        dv[u] = D[best_c];
                        for (const auto& [v, ei] : inst.uadj[u]) {
                            uint8_t ov = ev[ei];
                            uint8_t nv = F.mul_t[D[best_c]][U[v * r + best_c]];
                            if (ov == 0 && nv != 0) cur_E++;
                            else if (ov != 0 && nv == 0) cur_E--;
                            ev[ei] = nv;
                        }
                        if (cur_db == 0 && 2 * cur_E < res.best_E) {
                            res.best_E = 2 * cur_E;
                            res.best_U = U;
                            res.best_W = make_W(U);
                            stall = 0;
                            if (cur_E == 0) {
                                res.found = true;
                                global_found.store(true, std::memory_order_relaxed);
                                return res;
                            }
                        }
                    }
                }
            }
        }
        stall++;
        if (stall >= 12 && (stall % 5 == 0)) {
            int mw = 1;
            for (int ei = 0; ei < E_cnt; ++ei) if (ev[ei] != 0) { ewt[ei]++; if (ewt[ei] > mw) mw = ewt[ei]; }
            if (mw > 10) for (int& w : ewt) w = std::max(1, (w + 1) / 2);
        }
    }
    return res;
}

// ---------------- Mode 2: General M = U W^T Heat-Bath Gibbs + Breakout + Best-e_c Joint Switch ----------------
static WorkerResult run_general_gibbs(
    const Instance& inst,
    const PrimeField& F,
    uint64_t seed,
    int max_sweeps,
    bool use_warm,
    int warm_kick_verts,
    int sched_id,
    std::atomic<bool>& global_found
) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    const int M = inst.M, r = inst.r, p = F.p, n_mats = inst.n_mats;
    const int n_edges = static_cast<int>(inst.edges.size());
    const bool all_id = inst.all_identity;

    std::vector<uint8_t> U(M * r, 0), W(M * r, 0);
    if (use_warm && inst.has_init) {
        U = inst.init_U;
        W = inst.init_W;
        for (int row = 0; row < M; ++row) {
            if (inst.clamped_row[row]) continue;
            if (dot_fp(&U[row * r], &W[row * r], r, F) == 0) {
                while (true) {
                    for (int k = 0; k < r; ++k) {
                        U[row * r + k] = inst.fixed_zero_U[row * r + k] ? 0 : static_cast<uint8_t>(rng() % p);
                        W[row * r + k] = inst.fixed_zero_W[row * r + k] ? 0 : static_cast<uint8_t>(rng() % p);
                    }
                    if (dot_fp(&U[row * r], &W[row * r], r, F) != 0) break;
                }
            }
        }
        if (warm_kick_verts > 0) {
            std::vector<int> fvs;
            for (int v = 0; v < inst.N; ++v) if (!inst.clamped_row[v * inst.b]) fvs.push_back(v);
            std::shuffle(fvs.begin(), fvs.end(), rng);
            for (int ki = 0; ki < std::min(warm_kick_verts, static_cast<int>(fvs.size())); ++ki) {
                int v = fvs[ki];
                for (int c = 0; c < inst.b; ++c) {
                    int row = v * inst.b + c;
                    while (true) {
                        for (int k = 0; k < r; ++k) {
                            U[row * r + k] = inst.fixed_zero_U[row * r + k] ? 0 : static_cast<uint8_t>(rng() % p);
                            W[row * r + k] = inst.fixed_zero_W[row * r + k] ? 0 : static_cast<uint8_t>(rng() % p);
                        }
                        if (dot_fp(&U[row * r], &W[row * r], r, F) != 0) break;
                    }
                }
            }
        }
    } else {
        for (int row = 0; row < M; ++row) {
            if (inst.clamped_row[row]) {
                std::memcpy(&U[row * r], &inst.init_U[row * r], r);
                std::memcpy(&W[row * r], &inst.init_W[row * r], r);
                continue;
            }
            while (true) {
                for (int k = 0; k < r; ++k) {
                    U[row * r + k] = inst.fixed_zero_U[row * r + k] ? 0 : static_cast<uint8_t>(rng() % p);
                    W[row * r + k] = inst.fixed_zero_W[row * r + k] ? 0 : static_cast<uint8_t>(rng() % p);
                }
                if (dot_fp(&U[row * r], &W[row * r], r, F) != 0) break;
            }
        }
    }

    std::vector<std::vector<int>> free_cols_U(M), free_cols_W(M);
    std::vector<int> free_rows;
    for (int row = 0; row < M; ++row) {
        if (inst.clamped_row[row]) continue;
        free_rows.push_back(row);
        for (int k = 0; k < r; ++k) {
            if (!inst.fixed_zero_U[row * r + k]) free_cols_U[row].push_back(k);
            if (!inst.fixed_zero_W[row * r + k]) free_cols_W[row].push_back(k);
        }
    }

    std::vector<uint8_t> UR, WR;
    if (!all_id) {
        UR.assign(static_cast<size_t>(n_mats) * M * r, 0);
        WR.assign(static_cast<size_t>(n_mats) * M * r, 0);
        for (int row = 0; row < M; ++row) {
            for (int m = 0; m < n_mats; ++m) {
                const uint8_t* Rm = inst.R_mats[m].data();
                uint8_t* du = &UR[(static_cast<size_t>(m) * M + row) * r];
                uint8_t* dw = &WR[(static_cast<size_t>(m) * M + row) * r];
                for (int j = 0; j < r; ++j) {
                    uint32_t su = 0, sw = 0;
                    for (int i = 0; i < r; ++i) {
                        su += static_cast<uint32_t>(U[row * r + i]) * Rm[i * r + j];
                        sw += static_cast<uint32_t>(Rm[j * r + i]) * W[row * r + i];
                    }
                    du[j] = static_cast<uint8_t>(su % p);
                    dw[j] = static_cast<uint8_t>(sw % p);
                }
            }
        }
    }

    const int32_t PEN_DIAG = 3;
    std::vector<uint8_t> diag_val(M, 0);
    int cur_diag_bad = 0;
    for (int row = 0; row < M; ++row) {
        diag_val[row] = dot_fp(&U[row * r], &W[row * r], r, F);
        if (diag_val[row] == 0) cur_diag_bad++;
    }

    std::vector<uint8_t> edge_val(n_edges, 0);
    int cur_E = 0;
    for (int ei = 0; ei < n_edges; ++ei) {
        const auto& e = inst.edges[ei];
        uint8_t val = all_id
            ? dot_fp(&U[e.u * r], &W[e.v * r], r, F)
            : dot_fp(&U[e.u * r], &WR[(static_cast<size_t>(e.mat_id) * M + e.v) * r], r, F);
        edge_val[ei] = val;
        if (val != 0) cur_E++;
    }

    WorkerResult res;
    res.best_E = (cur_diag_bad == 0) ? cur_E : 1000000000;
    res.best_U = U;
    res.best_W = W;
    if (cur_E == 0 && cur_diag_bad == 0) {
        res.found = true;
        global_found.store(true, std::memory_order_relaxed);
        return res;
    }

    const double t_scale = 1.0 / std::log(static_cast<double>(p) + 1.0);
    double T_hi = ((sched_id % 3 == 0) ? 1.6 : ((sched_id % 3 == 1) ? 2.2 : 1.0)) * t_scale;
    double T_lo = 0.06 * t_scale;
    const int cycle_sweeps = std::max(80, max_sweeps / ((sched_id % 2 == 0) ? 2 : 4));

    std::vector<int> edge_wt(n_edges, 1);
    bool use_weights = (sched_id % 2 == 1);
    int32_t adj[256];
    double prob[256];
    int stall_sweeps = 0;

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        if ((sweep & 15) == 0 && global_found.load(std::memory_order_relaxed)) break;
        double frac = static_cast<double>(sweep % cycle_sweeps) / static_cast<double>(cycle_sweeps);
        double inv_T = 1.0 / (T_hi * std::pow(T_lo / T_hi, frac));

        for (int side = 0; side < 2; ++side) {
            bool update_U = (side == 0);
            std::shuffle(free_rows.begin(), free_rows.end(), rng);
            for (int row : free_rows) {
                const auto& fcols = update_U ? free_cols_U[row] : free_cols_W[row];
                const auto& elist = update_U ? inst.out_edges[row] : inst.in_edges[row];
                if (fcols.empty() || elist.empty()) continue;

                int n_fc = static_cast<int>(fcols.size());
                int start_k = static_cast<int>(rng() % n_fc);
                for (int fi = 0; fi < n_fc; ++fi) {
                    int k = fcols[(start_k + fi) % n_fc];
                    res.updates++;
                    std::memset(adj, 0, sizeof(int32_t) * p);
                    int32_t base_d = 0;
                    const uint8_t* inv_t = F.inv_t;
                    const uint8_t* neg_t = F.neg_t;

                    if (all_id) {
                        const uint8_t* other_mat = update_U ? W.data() : U.data();
                        for (int ei : elist) {
                            const auto& e = inst.edges[ei];
                            int other = update_U ? e.v : e.u;
                            uint8_t c = other_mat[other * r + k];
                            if (c == 0) continue;
                            int w_e = use_weights ? edge_wt[ei] : 1;
                            uint8_t ov = edge_val[ei];
                            if (ov == 0) { base_d += w_e; adj[0] -= w_e; }
                            else { uint8_t d0 = F.mul_t[neg_t[ov]][inv_t[c]]; adj[d0] -= w_e; }
                        }
                    } else {
                        for (int ei : elist) {
                            const auto& e = inst.edges[ei];
                            uint8_t c = update_U
                                ? WR[(static_cast<size_t>(e.mat_id) * M + e.v) * r + k]
                                : UR[(static_cast<size_t>(e.mat_id) * M + e.u) * r + k];
                            if (c == 0) continue;
                            int w_e = use_weights ? edge_wt[ei] : 1;
                            uint8_t ov = edge_val[ei];
                            if (ov == 0) { base_d += w_e; adj[0] -= w_e; }
                            else { uint8_t d0 = F.mul_t[neg_t[ov]][inv_t[c]]; adj[d0] -= w_e; }
                        }
                    }

                    uint8_t partner_k = update_U ? W[row * r + k] : U[row * r + k];
                    if (partner_k != 0) {
                        uint8_t dv = diag_val[row];
                        if (dv == 0) { base_d -= PEN_DIAG; adj[0] += PEN_DIAG; }
                        else { uint8_t d_zero = F.mul_t[neg_t[dv]][inv_t[partner_k]]; adj[d_zero] += PEN_DIAG; }
                    }

                    int32_t min_dE = 1000000000;
                    for (int d = 0; d < p; ++d) { int32_t dE = base_d + adj[d]; if (dE < min_dE) min_dE = dE; }
                    double sum_w = 0.0;
                    for (int d = 0; d < p; ++d) {
                        int32_t diff = (base_d + adj[d]) - min_dE;
                        double w = (diff == 0) ? 1.0 : ((diff * inv_T > 30.0) ? 0.0 : std::exp(-diff * inv_T));
                        prob[d] = w; sum_w += w;
                    }
                    double pick = u01(rng) * sum_w, acc = 0.0;
                    int chosen_d = 0;
                    for (int d = 0; d < p; ++d) { acc += prob[d]; if (pick <= acc) { chosen_d = d; break; } }
                    if (chosen_d == 0) continue;

                    uint8_t cd = static_cast<uint8_t>(chosen_d);
                    if (update_U) U[row * r + k] = F.add_t[U[row * r + k]][cd];
                    else W[row * r + k] = F.add_t[W[row * r + k]][cd];
                    if (partner_k != 0) {
                        uint8_t old_dv = diag_val[row];
                        uint8_t new_dv = F.add_t[old_dv][F.mul_t[cd][partner_k]];
                        if (old_dv == 0 && new_dv != 0) cur_diag_bad--;
                        else if (old_dv != 0 && new_dv == 0) cur_diag_bad++;
                        diag_val[row] = new_dv;
                    }

                    if (all_id) {
                        const uint8_t* other_mat = update_U ? W.data() : U.data();
                        for (int ei : elist) {
                            const auto& e = inst.edges[ei];
                            int other = update_U ? e.v : e.u;
                            uint8_t c = other_mat[other * r + k];
                            if (c == 0) continue;
                            uint8_t ov = edge_val[ei];
                            uint8_t nv = F.add_t[ov][F.mul_t[cd][c]];
                            if (ov == 0 && nv != 0) cur_E++;
                            else if (ov != 0 && nv == 0) cur_E--;
                            edge_val[ei] = nv;
                        }
                    } else {
                        for (int ei : elist) {
                            const auto& e = inst.edges[ei];
                            uint8_t c = update_U
                                ? WR[(static_cast<size_t>(e.mat_id) * M + e.v) * r + k]
                                : UR[(static_cast<size_t>(e.mat_id) * M + e.u) * r + k];
                            if (c == 0) continue;
                            uint8_t ov = edge_val[ei];
                            uint8_t nv = F.add_t[ov][F.mul_t[cd][c]];
                            if (ov == 0 && nv != 0) cur_E++;
                            else if (ov != 0 && nv == 0) cur_E--;
                            edge_val[ei] = nv;
                        }
                        if (update_U) {
                            for (int m = 0; m < n_mats; ++m) {
                                const uint8_t* Rrow = &inst.R_mats[m][k * r];
                                uint8_t* dst = &UR[(static_cast<size_t>(m) * M + row) * r];
                                for (int j = 0; j < r; ++j) if (Rrow[j] != 0) dst[j] = F.add_t[dst[j]][F.mul_t[cd][Rrow[j]]];
                            }
                        } else {
                            for (int m = 0; m < n_mats; ++m) {
                                const uint8_t* RTrow = &inst.R_mats_T[m][k * r];
                                uint8_t* dst = &WR[(static_cast<size_t>(m) * M + row) * r];
                                for (int i = 0; i < r; ++i) if (RTrow[i] != 0) dst[i] = F.add_t[dst[i]][F.mul_t[cd][RTrow[i]]];
                            }
                        }
                    }

                    if (cur_diag_bad == 0 && cur_E < res.best_E) {
                        res.best_E = cur_E;
                        res.best_U = U;
                        res.best_W = W;
                        stall_sweeps = 0;
                        if (cur_E == 0) {
                            res.found = true;
                            global_found.store(true, std::memory_order_relaxed);
                            return res;
                        }
                    }
                }
            }
        }

        // Fast exact best-e_c joint basis switch ONLY on odd sched_id (even restarts stay purely entangled!)
        if (all_id && (sched_id & 1) == 1 && (sweep & 3) == 0) {
            for (int row : free_rows) {
                int cur_W = (diag_val[row] == 0 ? PEN_DIAG : 0);
                for (int ei : inst.out_edges[row]) if (edge_val[ei] != 0) cur_W += (use_weights ? edge_wt[ei] : 1);
                for (int ei : inst.in_edges[row]) if (inst.edges[ei].u != row && edge_val[ei] != 0) cur_W += (use_weights ? edge_wt[ei] : 1);
                if (cur_W == 0) continue;

                int best_c = -1, best_W = cur_W;
                for (int c : free_cols_U[row]) {
                    if (inst.fixed_zero_W[row * r + c]) continue;
                    int cW = 0;
                    for (int ei : inst.out_edges[row]) {
                        int v = inst.edges[ei].v;
                        if (v != row && W[v * r + c] != 0) cW += (use_weights ? edge_wt[ei] : 1);
                    }
                    for (int ei : inst.in_edges[row]) {
                        int u = inst.edges[ei].u;
                        if (u != row && U[u * r + c] != 0) cW += (use_weights ? edge_wt[ei] : 1);
                    }
                    if (cW < best_W || (cW == best_W && (rng() & 3) == 0)) { best_W = cW; best_c = c; }
                }
                if (best_c != -1) {
                    std::memset(&U[row * r], 0, r);
                    std::memset(&W[row * r], 0, r);
                    U[row * r + best_c] = 1;
                    W[row * r + best_c] = 1;
                    if (diag_val[row] == 0) cur_diag_bad--;
                    diag_val[row] = 1;
                    for (int ei : inst.out_edges[row]) {
                        int v = inst.edges[ei].v;
                        uint8_t ov = edge_val[ei];
                        uint8_t nv = W[v * r + best_c];
                        if (ov == 0 && nv != 0) cur_E++;
                        else if (ov != 0 && nv == 0) cur_E--;
                        edge_val[ei] = nv;
                    }
                    for (int ei : inst.in_edges[row]) {
                        int u = inst.edges[ei].u;
                        if (u == row) continue;
                        uint8_t ov = edge_val[ei];
                        uint8_t nv = U[u * r + best_c];
                        if (ov == 0 && nv != 0) cur_E++;
                        else if (ov != 0 && nv == 0) cur_E--;
                        edge_val[ei] = nv;
                    }
                    if (cur_diag_bad == 0 && cur_E < res.best_E) {
                        res.best_E = cur_E;
                        res.best_U = U;
                        res.best_W = W;
                        stall_sweeps = 0;
                        if (cur_E == 0) {
                            res.found = true;
                            global_found.store(true, std::memory_order_relaxed);
                            return res;
                        }
                    }
                }
            }
        }

        stall_sweeps++;
        if (use_weights && stall_sweeps >= 15 && (stall_sweeps % 6 == 0)) {
            int max_w = 1;
            for (int ei = 0; ei < n_edges; ++ei) {
                if (edge_val[ei] != 0) { edge_wt[ei] = std::min(12, edge_wt[ei] + 1); if (edge_wt[ei] > max_w) max_w = edge_wt[ei]; }
            }
            if (max_w >= 10) for (int& w : edge_wt) w = std::max(1, (w + 1) / 2);
        }
    }
    return res;
}

int main(int argc, char** argv) {
    if (argc < 8) {
        std::cerr << "Usage: " << argv[0] << " <inst.txt> <out.txt> <restarts> <sweeps> <sym_d_last> <threads> <seed> [warm_kick_verts]\n";
        return 1;
    }
    std::string inst_path = argv[1];
    std::string out_path = argv[2];
    int n_restarts = std::atoi(argv[3]);
    int max_sweeps = std::atoi(argv[4]);
    int sym_d_last = std::atoi(argv[5]); // 0 = general U W^T; >0 = symmetric U D U^T with D[r-1]=sym_d_last; -1 = 50/50 hybrid!
    int n_threads = std::atoi(argv[6]);
    uint64_t base_seed = std::strtoull(argv[7], nullptr, 10);
    int warm_kick = (argc >= 9) ? std::atoi(argv[8]) : 0;

    omp_set_num_threads(n_threads);
    Instance inst = load_instance(inst_path);
    PrimeField F;
    F.init(inst.p);

    // Quadratic non-residue for hybrid symmetric mode over odd p
    uint8_t qnr = 1;
    if (inst.p > 2) {
        for (int g = 2; g < inst.p; ++g) {
            bool is_sq = false;
            for (int x = 1; x < inst.p; ++x) if ((x * x) % inst.p == g) { is_sq = true; break; }
            if (!is_sq) { qnr = static_cast<uint8_t>(g); break; }
        }
    }

    auto t0 = std::chrono::steady_clock::now();
    std::atomic<bool> global_found(false);
    std::vector<WorkerResult> results(n_restarts);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int ri = 0; ri < n_restarts; ++ri) {
        if (global_found.load(std::memory_order_relaxed)) continue;
        bool use_w = inst.has_init && (ri < (3 * n_restarts) / 4);
        int kw = (warm_kick <= 0 || ri == 0) ? 0 : (1 + (ri % warm_kick));
        if (!inst.has_init) use_w = false;
        uint64_t sd = base_seed + 1000003ULL * (ri + 1);
        if (sym_d_last > 0 && inst.all_identity) {
            results[ri] = run_sym_gibbs(inst, F, static_cast<uint8_t>(sym_d_last), sd, max_sweeps, use_w, kw, ri, global_found);
        } else if (sym_d_last < 0 && inst.all_identity && (ri % 3 != 0)) {
            uint8_t dl = (ri % 3 == 1) ? 1 : qnr;
            results[ri] = run_sym_gibbs(inst, F, dl, sd, max_sweeps, use_w, kw, ri, global_found);
        } else {
            results[ri] = run_general_gibbs(inst, F, sd, max_sweeps, use_w, kw, ri, global_found);
        }
    }

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    int best_ri = -1;
    int best_E = 1000000000;
    long long total_upd = 0;
    for (int ri = 0; ri < n_restarts; ++ri) {
        total_upd += results[ri].updates;
        if (!results[ri].best_U.empty() && results[ri].best_E < best_E) {
            best_E = results[ri].best_E;
            best_ri = ri;
        }
    }

    int recheck_E = (best_ri >= 0) ? verify_exact(inst, F, results[best_ri].best_U, results[best_ri].best_W) : best_E;
    assert(recheck_E == best_E);
    if (best_E == 0) {
        normalize_diag_to_1(inst, F, results[best_ri].best_U, results[best_ri].best_W);
        assert(verify_exact(inst, F, results[best_ri].best_U, results[best_ri].best_W) == 0);
    }

    std::ofstream fout(out_path);
    fout << "FOUND " << (best_E == 0 ? 1 : 0) << "\n";
    fout << "BEST_E " << best_E << "\n";
    fout << "PROJECTIONS " << total_upd << "\n";
    fout << "ELAPSED_S " << dt << "\n";
    if (best_E == 0) {
        fout << "U\n";
        for (int i = 0; i < inst.M; ++i) {
            for (int j = 0; j < inst.r; ++j) {
                fout << static_cast<int>(results[best_ri].best_U[i * inst.r + j]) << (j + 1 == inst.r ? '\n' : ' ');
            }
        }
        fout << "W\n";
        for (int i = 0; i < inst.M; ++i) {
            for (int j = 0; j < inst.r; ++j) {
                fout << static_cast<int>(results[best_ri].best_W[i * inst.r + j]) << (j + 1 == inst.r ? '\n' : ' ');
            }
        }
    }
    return 0;
}
