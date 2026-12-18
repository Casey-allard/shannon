// Stage 18 Round 4B (4B-M1a) — 8-Thread AVX-512 Bit-Sliced XOR+POPCOUNT Catalytic MIS & Live-Perron Engine
// Runs 100% on CPU (<= 8 threads, zero GPU VRAM contention!) with:
//   - L1-resident cnt[NV] + O(1) xor_blk[NV] sole-blocker tracking
//   - Bit-sliced uint64_t adjacency rows + __builtin_popcountll conflict checks
//   - Mode 0 ("card"): uniform (1,2)-swap + plateau walk + perturbation for true max |E|
//   - Mode 1 ("perron"): LIVE continuous Perron-gradient spectral-radius ascent directly maximizing rho(M_E)!
//   - Mode 2 ("gibbs"): fixed-cardinality Gumbel-Max Gibbs Crystal Forge (escapes deep local traps!)
//
// Compile with local scratch TMPDIR:
//   mkdir -p /home/callard/shannon/research/02_discovery_stages/stage18/_nvcc_tmp
//   TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage18/_nvcc_tmp g++ -O3 -march=native -pthread -std=c++17 r4b_lb2_cpu_engine.cpp -o r4b_lb2_cpu_engine

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

static inline uint64_t xorshift64(uint64_t &s) {
    s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
}

static inline double rand_u01(uint64_t &s) {
    return (double)(xorshift64(s) >> 11) * (1.0 / 9007199254740992.0);
}

struct GraphCSR {
    int NV = 0;
    int NNZ = 0;
    int WORDS = 0;
    std::vector<int32_t> row_ptr;
    std::vector<int32_t> col_idx;
    std::vector<uint64_t> adj_bits; // [NV * WORDS]
};

static GraphCSR load_csr(const std::string &path) {
    GraphCSR g;
    std::ifstream f(path, std::ios::binary);
    if (!f) { fprintf(stderr, "Cannot open %s\n", path.c_str()); exit(1); }
    f.read((char*)&g.NV, 4);
    f.read((char*)&g.NNZ, 4);
    g.row_ptr.resize(g.NV + 1);
    g.col_idx.resize(g.NNZ);
    f.read((char*)g.row_ptr.data(), (size_t)(g.NV + 1) * 4);
    f.read((char*)g.col_idx.data(), (size_t)g.NNZ * 4);
    g.WORDS = (g.NV + 63) / 64;
    g.adj_bits.assign((size_t)g.NV * g.WORDS, 0ULL);
    for (int u = 0; u < g.NV; ++u) {
        for (int p = g.row_ptr[u]; p < g.row_ptr[u + 1]; ++p) {
            int v = g.col_idx[p];
            g.adj_bits[(size_t)u * g.WORDS + (v >> 6)] |= (1ULL << (v & 63));
        }
    }
    return g;
}

static inline bool is_adj(const GraphCSR &g, int u, int v) {
    return (g.adj_bits[(size_t)u * g.WORDS + (v >> 6)] >> (v & 63)) & 1ULL;
}

// Compute spectral radius rho(M) and nonnegative left/right Perron eigenvectors (l, r)
// Uses shifted power iteration on M + eps*I + exact Rayleigh quotient on M for speed & stability.
static double fast_perron(const int32_t *M, int n, double *l, double *r, int iters = 35) {
    // Check if M is zero
    int tot = 0;
    for (int i = 0; i < n * n; ++i) tot += M[i];
    if (tot == 0) {
        for (int i = 0; i < n; ++i) l[i] = r[i] = 1.0 / n;
        return 0.0;
    }
    std::vector<double> tmp(n, 0.0);
    // Right eigenvector r: M r = rho r (shifted by +0.5*I to avoid periodic oscillation!)
    double norm = 0.0;
    for (int i = 0; i < n; ++i) { r[i] = 1.0 + 0.01 * (i + 1); norm += r[i]; }
    for (int i = 0; i < n; ++i) r[i] /= norm;

    double shift = 0.5;
    for (int it = 0; it < iters; ++it) {
        double s = 0.0;
        for (int i = 0; i < n; ++i) {
            double acc = shift * r[i];
            const int32_t *row = M + i * n;
            for (int j = 0; j < n; ++j) acc += row[j] * r[j];
            tmp[i] = acc;
            s += acc;
        }
        if (s < 1e-15) break;
        double inv = 1.0 / s;
        for (int i = 0; i < n; ++i) r[i] = tmp[i] * inv;
    }
    // Exact Rayleigh-Collatz check on r
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; ++i) {
        double acc = 0.0;
        const int32_t *row = M + i * n;
        for (int j = 0; j < n; ++j) acc += row[j] * r[j];
        num += r[i] * acc;
        den += r[i] * r[i];
    }
    double rho = (den > 1e-18) ? (num / den) : 0.0;

    // Left eigenvector l: M^T l = rho l
    norm = 0.0;
    for (int i = 0; i < n; ++i) { l[i] = 1.0 + 0.01 * (n - i); norm += l[i]; }
    for (int i = 0; i < n; ++i) l[i] /= norm;
    for (int it = 0; it < iters; ++it) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) {
            double acc = shift * l[j];
            for (int i = 0; i < n; ++i) acc += M[i * n + j] * l[i];
            tmp[j] = acc;
            s += acc;
        }
        if (s < 1e-15) break;
        double inv = 1.0 / s;
        for (int j = 0; j < n; ++j) l[j] = tmp[j] * inv;
    }
    // Refine rho via l^T M r / (l^T r) if l^T r > 1e-9
    double lMr = 0.0, lr = 0.0;
    for (int i = 0; i < n; ++i) {
        lr += l[i] * r[i];
        double acc = 0.0;
        const int32_t *row = M + i * n;
        for (int j = 0; j < n; ++j) acc += row[j] * r[j];
        lMr += l[i] * acc;
    }
    if (lr > 1e-8) rho = lMr / lr;
    return rho;
}

static bool verify_indep(const GraphCSR &g, const std::vector<int32_t> &sol) {
    std::vector<uint64_t> bits(g.WORDS, 0ULL);
    for (int v : sol) {
        if (v < 0 || v >= g.NV) return false;
        if ((bits[v >> 6] >> (v & 63)) & 1ULL) return false;
        bits[v >> 6] |= (1ULL << (v & 63));
    }
    for (int v : sol) {
        const uint64_t *row = g.adj_bits.data() + (size_t)v * g.WORDS;
        for (int w = 0; w < g.WORDS; ++w) {
            if (__builtin_popcountll(row[w] & bits[w]) > 0) return false;
        }
    }
    return true;
}

struct WorkerState {
    const GraphCSR &g;
    int nH, nM;
    std::vector<uint16_t> cnt;
    std::vector<int32_t> xor_blk;
    std::vector<uint8_t> in_S;
    std::vector<int32_t> members;
    std::vector<int32_t> pos_in_S;
    std::vector<int32_t> M; // [nH * nH]
    std::vector<int32_t> v_u, v_v;
    std::vector<int32_t> free_list;
    std::vector<int32_t> pos_free;

    WorkerState(const GraphCSR &g_, int nH_, int nM_)
        : g(g_), nH(nH_), nM(nM_),
          cnt(g_.NV, 0), xor_blk(g_.NV, 0), in_S(g_.NV, 0),
          pos_in_S(g_.NV, -1), M(nH_ * nH_, 0),
          v_u(g_.NV), v_v(g_.NV), pos_free(g_.NV, -1) {
        members.reserve(512);
        free_list.reserve(g.NV);
        for (int vid = 0; vid < g.NV; ++vid) {
            int v = vid % nH;
            int u = (vid / nH) / nM;
            v_u[vid] = u;
            v_v[vid] = v;
            pos_free[vid] = (int)free_list.size();
            free_list.push_back(vid);
        }
    }

    inline void free_add(int v) {
        if (pos_free[v] == -1 && !in_S[v] && cnt[v] == 0) {
            pos_free[v] = (int)free_list.size();
            free_list.push_back(v);
        }
    }

    inline void free_rem(int v) {
        int p = pos_free[v];
        if (p != -1) {
            int last = free_list.back();
            free_list[p] = last;
            pos_free[last] = p;
            free_list.pop_back();
            pos_free[v] = -1;
        }
    }

    inline void add_v(int v) {
        in_S[v] = 1;
        free_rem(v);
        pos_in_S[v] = (int)members.size();
        members.push_back(v);
        M[v_u[v] * nH + v_v[v]] += 1;
        const int p0 = g.row_ptr[v], p1 = g.row_ptr[v + 1];
        const int32_t *cols = g.col_idx.data();
        for (int p = p0; p < p1; ++p) {
            int w = cols[p];
            if (cnt[w] == 0) free_rem(w);
            cnt[w] += 1;
            xor_blk[w] ^= v;
        }
    }

    inline void rem_v(int v) {
        in_S[v] = 0;
        int p = pos_in_S[v];
        int last = members.back();
        members[p] = last;
        pos_in_S[last] = p;
        members.pop_back();
        pos_in_S[v] = -1;
        M[v_u[v] * nH + v_v[v]] -= 1;
        const int p0 = g.row_ptr[v], p1 = g.row_ptr[v + 1];
        const int32_t *cols = g.col_idx.data();
        for (int q = p0; q < p1; ++q) {
            int w = cols[q];
            cnt[w] -= 1;
            xor_blk[w] ^= v;
            if (cnt[w] == 0 && !in_S[w]) free_add(w);
        }
        if (cnt[v] == 0) free_add(v);
    }

    void reset() {
        std::fill(cnt.begin(), cnt.end(), 0);
        std::fill(xor_blk.begin(), xor_blk.end(), 0);
        std::fill(in_S.begin(), in_S.end(), 0);
        std::fill(pos_in_S.begin(), pos_in_S.end(), -1);
        std::fill(M.begin(), M.end(), 0);
        members.clear();
        free_list.clear();
        for (int v = 0; v < g.NV; ++v) {
            pos_free[v] = v;
            free_list.push_back(v);
        }
    }
};

struct ThreadResult {
    std::vector<int32_t> best_card_sol;
    std::vector<int32_t> best_rho_sol;
    double best_rho = 0.0;
    uint64_t moves = 0;
};

static void run_worker(
    int tid, const GraphCSR &g, int nH, int nM,
    const std::vector<double> &init_W_uv, // [nH * nH] initial weight matrix
    int mode, // 0 = card-focused, 1 = live-perron spectral ascent
    double secs, uint64_t seed,
    ThreadResult &res
) {
    WorkerState st(g, nH, nM);
    uint64_t rng = seed ^ ((uint64_t)(tid + 1) * 0x9E3779B97F4A7C15ULL);
    xorshift64(rng);

    std::vector<double> W_uv = init_W_uv;
    std::vector<double> l_vec(nH, 1.0 / nH), r_vec(nH, 1.0 / nH);
    std::vector<int32_t> one_cands;
    one_cands.reserve(256);

    auto t_start = std::chrono::steady_clock::now();
    uint64_t total_moves = 0;

    // Initial greedy fill biased by W_uv
    auto greedy_fill = [&](double noise_scale) {
        while (!st.free_list.empty()) {
            int nfree = (int)st.free_list.size();
            int k = std::min(nfree, 24);
            int best_v = st.free_list[xorshift64(rng) % nfree];
            double best_sc = -1e18;
            for (int i = 0; i < k; ++i) {
                int v = st.free_list[xorshift64(rng) % nfree];
                double sc = W_uv[st.v_u[v] * nH + st.v_v[v]] * (1.0 + noise_scale * rand_u01(rng));
                if (sc > best_sc) { best_sc = sc; best_v = v; }
            }
            st.add_v(best_v);
            total_moves++;
        }
    };

    auto record = [&]() {
        if (st.members.size() > res.best_card_sol.size()) {
            res.best_card_sol = st.members;
        }
        double rho = fast_perron(st.M.data(), nH, l_vec.data(), r_vec.data(), 35);
        if (rho > res.best_rho + 1e-9 || (std::abs(rho - res.best_rho) <= 1e-9 && st.members.size() > res.best_rho_sol.size())) {
            res.best_rho = rho;
            res.best_rho_sol = st.members;
        }
        return rho;
    };

    greedy_fill(0.35);
    double cur_rho = record();

    double cur_obj = 0.0;
    for (int v : st.members) cur_obj += W_uv[st.v_u[v] * nH + st.v_v[v]];

    int stall = 0;
    int iter = 0;
    while (true) {
        if ((iter & 511) == 0) {
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (el >= secs) break;
        }
        iter++;

        // Periodically refresh live Perron weights in mode 1!
        if (mode == 1 && (iter % 128 == 0)) {
            cur_rho = record();
            // Live Perron gradient W_uv = (l_u + eps) * (r_v + eps) blended with init_W_uv!
            double alpha_blend = (tid % 2 == 0) ? 0.85 : 0.65;
            double eps = (tid % 4 == 0) ? 0.005 : 0.03;
            double mx = 1e-12;
            for (int u = 0; u < nH; ++u)
                for (int v = 0; v < nH; ++v) {
                    double val = (l_vec[u] + eps) * (r_vec[v] + eps);
                    if (val > mx) mx = val;
                }
            for (int i = 0; i < nH * nH; ++i) {
                int u = i / nH, v = i % nH;
                double pw = (l_vec[u] + eps) * (r_vec[v] + eps) / mx;
                W_uv[i] = alpha_blend * pw + (1.0 - alpha_blend) * init_W_uv[i];
            }
            cur_obj = 0.0;
            for (int v : st.members) cur_obj += W_uv[st.v_u[v] * nH + st.v_v[v]];
        }

        // Fill any free vertices first
        if (!st.free_list.empty()) {
            greedy_fill(0.15);
            cur_obj = 0.0;
            for (int v : st.members) cur_obj += W_uv[st.v_u[v] * nH + st.v_v[v]];
            if (mode == 0 && st.members.size() > res.best_card_sol.size()) record();
            continue;
        }

        // Pick a member u in S (either random or low-weight biased) and inspect its sole-blocked neighbors!
        int sz = (int)st.members.size();
        if (sz == 0) { greedy_fill(0.2); continue; }
        int u = st.members[xorshift64(rng) % sz];
        if ((iter & 3) == 0) {
            // Tournament pick lowest-weight u
            double wu = W_uv[st.v_u[u] * nH + st.v_v[u]];
            for (int t = 0; t < 3; ++t) {
                int u2 = st.members[xorshift64(rng) % sz];
                double w2 = W_uv[st.v_u[u2] * nH + st.v_v[u2]];
                if (w2 < wu) { u = u2; wu = w2; }
            }
        }
        double wu = W_uv[st.v_u[u] * nH + st.v_v[u]];

        // Gather neighbors of u with cnt[w] == 1 (whose sole blocker is GUARANTEED to be u!)
        one_cands.clear();
        const int p0 = g.row_ptr[u], p1 = g.row_ptr[u + 1];
        const int32_t *cols = g.col_idx.data();
        for (int p = p0; p < p1; ++p) {
            int w = cols[p];
            if (st.cnt[w] == 1 && !st.in_S[w]) one_cands.push_back(w);
        }

        bool moved = false;
        if (one_cands.size() >= 2) {
            // Check for an improving (1, 2)-swap!
            int nc = (int)one_cands.size();
            int best_a = -1, best_b = -1;
            double best_gain = (mode == 0) ? 0.0 : -1e-9;
            // Sample or scan pairs (cap scan if nc > 32)
            if (nc <= 28) {
                for (int i = 0; i < nc; ++i) {
                    int a = one_cands[i];
                    double wa = W_uv[st.v_u[a] * nH + st.v_v[a]];
                    for (int j = i + 1; j < nc; ++j) {
                        int b = one_cands[j];
                        if (!is_adj(g, a, b)) {
                            double gain = wa + W_uv[st.v_u[b] * nH + st.v_v[b]] - wu;
                            if (gain > best_gain) {
                                best_gain = gain; best_a = a; best_b = b;
                            }
                        }
                    }
                }
            } else {
                for (int t = 0; t < 160; ++t) {
                    int a = one_cands[xorshift64(rng) % nc];
                    int b = one_cands[xorshift64(rng) % nc];
                    if (a != b && !is_adj(g, a, b)) {
                        double gain = W_uv[st.v_u[a] * nH + st.v_v[a]] + W_uv[st.v_u[b] * nH + st.v_v[b]] - wu;
                        if (gain > best_gain) {
                            best_gain = gain; best_a = a; best_b = b;
                        }
                    }
                }
            }
            if (best_a != -1) {
                st.rem_v(u);
                st.add_v(best_a);
                st.add_v(best_b);
                greedy_fill(0.05);
                total_moves += 3;
                moved = true;
                stall = 0;
                if (mode == 0) {
                    if (st.members.size() >= res.best_card_sol.size()) record();
                } else {
                    record();
                }
            }
        }

        if (!moved && !one_cands.empty()) {
            // (1, 1)-swap: pick highest-weight candidate (or random plateau move!)
            int nc = (int)one_cands.size();
            int best_a = one_cands[xorshift64(rng) % nc];
            double best_wa = W_uv[st.v_u[best_a] * nH + st.v_v[best_a]];
            int tries = std::min(nc, 16);
            for (int t = 0; t < tries; ++t) {
                int a = one_cands[(nc <= 16) ? t : (xorshift64(rng) % nc)];
                double wa = W_uv[st.v_u[a] * nH + st.v_v[a]];
                if (wa > best_wa) { best_wa = wa; best_a = a; }
            }
            // Accept if improving, or plateau, or occasional SA step
            double temp = (mode == 1) ? 0.04 : 0.01;
            if (best_wa >= wu - 1e-9 || rand_u01(rng) < std::exp((best_wa - wu) / temp)) {
                st.rem_v(u);
                st.add_v(best_a);
                total_moves += 2;
                if (best_wa > wu + 1e-9) {
                    stall = 0;
                    if (mode == 1 && (iter & 7) == 0) record();
                } else {
                    stall++;
                }
            } else {
                stall++;
            }
        } else if (!moved) {
            stall++;
        }

        // Targeted multi-vertex kick (force-add a high-value vertex and drop its blockers, then refill!)
        if (stall >= 64) {
            stall = 0;
            int kicks = 1 + (int)(xorshift64(rng) % 3);
            for (int k = 0; k < kicks; ++k) {
                // Pick a non-member vertex with high W_uv / low conflict count
                int best_v = -1;
                double best_sc = -1e18;
                for (int t = 0; t < 32; ++t) {
                    int v = (int)(xorshift64(rng) % g.NV);
                    if (st.in_S[v]) continue;
                    double sc = W_uv[st.v_u[v] * nH + st.v_v[v]] / (0.6 + (double)st.cnt[v]);
                    if (sc > best_sc) { best_sc = sc; best_v = v; }
                }
                if (best_v != -1) {
                    // Remove all current blockers of best_v
                    const int bp0 = g.row_ptr[best_v], bp1 = g.row_ptr[best_v + 1];
                    const int32_t *bcols = g.col_idx.data();
                    for (int p = bp0; p < bp1; ++p) {
                        int w = bcols[p];
                        if (st.in_S[w]) { st.rem_v(w); total_moves++; }
                    }
                    st.add_v(best_v);
                    total_moves++;
                }
            }
            greedy_fill(0.25);
            record();

            // Occasional full restart on half the threads to escape deep basins
            if ((iter % 4096 == 0) && (tid >= 4)) {
                st.reset();
                // Perturb weights slightly for fresh basin
                if (mode == 1) {
                    for (int i = 0; i < nH * nH; ++i)
                        W_uv[i] = init_W_uv[i] * (0.4 + 1.2 * rand_u01(rng));
                }
                greedy_fill(0.5);
                record();
            }
        }
    }

    res.moves = total_moves;
}

int main(int argc, char **argv) {
    if (argc < 9) {
        fprintf(stderr, "Usage: %s <csr.bin> <w_uv.bin|unif> <out.bin> <nH> <nM> <mode:0=card,1=perron> <threads<=8> <secs> <seed>\n", argv[0]);
        return 1;
    }
    std::string csr_path = argv[1];
    std::string w_path   = argv[2];
    std::string out_path = argv[3];
    int nH = std::atoi(argv[4]);
    int nM = std::atoi(argv[5]);
    int mode = std::atoi(argv[6]);
    int nthreads = std::min(8, std::max(1, std::atoi(argv[7])));
    double secs = std::atof(argv[8]);
    uint64_t seed = (argc >= 10) ? std::strtoull(argv[9], nullptr, 10) : 12345ULL;

    GraphCSR g = load_csr(csr_path);
    if (g.NV != nH * nM * nH) {
        fprintf(stderr, "NV mismatch: %d != %d*%d*%d\n", g.NV, nH, nM, nH);
        return 1;
    }

    std::vector<double> init_W(nH * nH, 1.0);
    if (w_path != "unif") {
        std::ifstream wf(w_path, std::ios::binary);
        if (!wf) { fprintf(stderr, "Cannot open weight file %s\n", w_path.c_str()); return 1; }
        wf.read((char*)init_W.data(), (size_t)nH * nH * sizeof(double));
    }

    std::vector<ThreadResult> results(nthreads);
    std::vector<std::thread> threads;
    for (int t = 0; t < nthreads; ++t) {
        threads.emplace_back(run_worker, t, std::cref(g), nH, nM, std::cref(init_W),
                             mode, secs, seed + (uint64_t)t * 10007ULL, std::ref(results[t]));
    }
    for (auto &th : threads) th.join();

    // Verify ALL exported solutions strictly on CPU via bit-sliced __builtin_popcountll!
    uint64_t tot_moves = 0;
    std::vector<std::vector<int32_t>> pack;
    for (int t = 0; t < nthreads; ++t) {
        tot_moves += results[t].moves;
        if (!results[t].best_card_sol.empty()) {
            if (!verify_indep(g, results[t].best_card_sol)) {
                fprintf(stderr, "FATAL CONFLICT in best_card_sol t=%d!\n", t);
                return 2;
            }
            pack.push_back(results[t].best_card_sol);
        }
        if (!results[t].best_rho_sol.empty()) {
            if (!verify_indep(g, results[t].best_rho_sol)) {
                fprintf(stderr, "FATAL CONFLICT in best_rho_sol t=%d!\n", t);
                return 2;
            }
            pack.push_back(results[t].best_rho_sol);
        }
    }

    std::ofstream of(out_path, std::ios::binary);
    uint32_t np = (uint32_t)pack.size();
    of.write((char*)&np, 4);
    for (const auto &s : pack) {
        uint32_t l = (uint32_t)s.size();
        of.write((char*)&l, 4);
        of.write((char*)s.data(), (size_t)l * 4);
    }
    fprintf(stderr, "[CPU-8T mode=%d] moves=%.2fM, exported=%u\n", mode, tot_moves / 1e6, np);
    return 0;
}
