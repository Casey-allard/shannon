// flat_is_sa.cpp — Fast exact-DFT Simulated Annealing solver
// Minimizes max_{xi!=0} p_hat(xi), nz_L2/N, or tests hard-capped feasibility
// (min conflicts subject to max_{xi!=0} p_hat(xi) <= cap) over fixed-size
// independent sets I in IS(C_q^{\boxtimes d}).
//
// Compile: g++ -O3 -march=native -std=c++20 -pthread flat_is_sa.cpp -o flat_is_sa
// (Delete compiled binary before finishing!)
//
// Usage:
//   ./flat_is_sa <q> <d> <M> <mode: linf|l2|cap:X> <restarts> <iters> <seed|none> <rng_seed> <out_json> [threads]

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

struct Config {
    int q = 7;
    int d = 4;
    int N = 0;
    int M = 100;
    int K = 0;
    std::string mode = "linf"; // "linf", "l2", or "cap:<double>"
    bool is_cap = false;
    double cap_val = 0.0;
    int restarts = 8;
    long long iters = 200000;
    std::string seed_file = "none";
    uint64_t rng_seed = 12345;
    std::string out_json = "out.json";
    int n_threads = 8;
    double l2_tie = 1e-3;
};

struct Precomp {
    int q, d, N, K;
    std::vector<std::vector<uint8_t>> xi; // [d][K]
    std::vector<int> b_shell;             // [K]
    std::vector<int> w_h;                 // [K]
    std::vector<double> ctab;             // [256]
    std::vector<double> stab;             // [256]
    std::vector<std::vector<int>> adj;    // [N][3^d - 1]
    std::vector<std::vector<uint8_t>> coords; // [N][d]
    std::vector<int> strides;             // [d]
};

static int encode(const std::vector<int>& c, const std::vector<int>& strides) {
    int idx = 0;
    for (size_t i = 0; i < c.size(); ++i) idx += c[i] * strides[i];
    return idx;
}

static Precomp build_precomp(int q, int d) {
    Precomp P;
    P.q = q;
    P.d = d;
    P.strides.assign(d, 1);
    for (int i = d - 2; i >= 0; --i) P.strides[i] = P.strides[i + 1] * q;
    P.N = P.strides[0] * q;

    P.coords.assign(P.N, std::vector<uint8_t>(d, 0));
    for (int v = 0; v < P.N; ++v) {
        int tmp = v;
        for (int i = d - 1; i >= 0; --i) {
            P.coords[v][i] = (uint8_t)(tmp % q);
            tmp /= q;
        }
    }

    int h1 = q / 2, h2 = q - q / 2;
    std::vector<std::vector<uint8_t>> xi_tmp(d);
    for (int v = 1; v < P.N; ++v) {
        int neg = 0;
        for (int i = 0; i < d; ++i) {
            int c = (q - P.coords[v][i]) % q;
            neg += c * P.strides[i];
        }
        if (v < neg) {
            int b = 0, w = 0;
            for (int i = 0; i < d; ++i) {
                uint8_t c = P.coords[v][i];
                xi_tmp[i].push_back(c);
                if (c == h1 || c == h2) ++b;
                if (c != 0) ++w;
            }
            P.b_shell.push_back(b);
            P.w_h.push_back(w);
        }
    }
    P.K = (int)P.b_shell.size();
    P.xi = std::move(xi_tmp);

    const double two_pi_q = 2.0 * M_PI / (double)q;
    P.ctab.resize(256);
    P.stab.resize(256);
    for (int a = 0; a < 256; ++a) {
        int r = a % q;
        P.ctab[a] = std::cos(two_pi_q * r);
        P.stab[a] = std::sin(two_pi_q * r);
    }

    int n_off = 1;
    for (int i = 0; i < d; ++i) n_off *= 3;
    std::vector<std::vector<int>> offs;
    offs.reserve(n_off - 1);
    for (int m = 0; m < n_off; ++m) {
        int tmp = m;
        std::vector<int> off(d);
        bool zero = true;
        for (int i = 0; i < d; ++i) {
            int o = (tmp % 3) - 1;
            tmp /= 3;
            off[i] = o;
            if (o != 0) zero = false;
        }
        if (!zero) offs.push_back(std::move(off));
    }

    P.adj.assign(P.N, std::vector<int>());
    std::vector<int> nc(d);
    for (int v = 0; v < P.N; ++v) {
        P.adj[v].reserve(n_off - 1);
        for (const auto& off : offs) {
            for (int i = 0; i < d; ++i) {
                int c = (int)P.coords[v][i] + off[i];
                if (c < 0) c += q;
                else if (c >= q) c -= q;
                nc[i] = c;
            }
            P.adj[v].push_back(encode(nc, P.strides));
        }
    }
    return P;
}

static std::vector<int> load_seed(const std::string& path, const Precomp& P) {
    std::vector<int> verts;
    if (path == "none") return verts;
    std::ifstream ifs(path);
    if (!ifs) {
        std::cerr << "Failed to open seed file: " << path << "\n";
        std::exit(1);
    }
    std::string line;
    std::vector<int> c(P.d);
    while (std::getline(ifs, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        bool ok = true;
        for (int i = 0; i < P.d; ++i) {
            if (!(iss >> c[i])) { ok = false; break; }
            c[i] = ((c[i] % P.q) + P.q) % P.q;
        }
        if (ok) verts.push_back(encode(c, P.strides));
    }
    return verts;
}

struct Result {
    bool valid = false;
    bool cap_hit = false;
    double best_max_nz = 1e30;
    double best_nz_l2_over_N = 1e30;
    double best_tv = 1e30;
    int peak_k = -1;
    int peak_b = -1;
    int peak_wH = -1;
    int min_conflicts_seen = 1e9;
    int min_conf_under_cap = 1e9;
    double best_cap_max_nz = 1e30;
    std::vector<int> verts;
    std::string tag;
};

static inline uint8_t dot_mod(const Precomp& P, int v, int k) {
    const auto& cv = P.coords[v];
    int s = 0;
    for (int i = 0; i < P.d; ++i) s += (int)P.xi[i][k] * (int)cv[i];
    return (uint8_t)s;
}

static void recompute_dft(const Precomp& P, const std::vector<int>& I,
                          std::vector<double>& re, std::vector<double>& im,
                          double& max_p, double& sum_p2, int& peak_k) {
    const int K = P.K;
    const double invM = 1.0 / (double)I.size();
    re.assign(K, 0.0);
    im.assign(K, 0.0);
    for (int v : I) {
        const auto& cv = P.coords[v];
        if (P.d == 4) {
            int c0 = cv[0], c1 = cv[1], c2 = cv[2], c3 = cv[3];
            const uint8_t* x0 = P.xi[0].data();
            const uint8_t* x1 = P.xi[1].data();
            const uint8_t* x2 = P.xi[2].data();
            const uint8_t* x3 = P.xi[3].data();
            for (int k = 0; k < K; ++k) {
                int a = x0[k]*c0 + x1[k]*c1 + x2[k]*c2 + x3[k]*c3;
                re[k] += P.ctab[a];
                im[k] += P.stab[a];
            }
        } else if (P.d == 5) {
            int c0 = cv[0], c1 = cv[1], c2 = cv[2], c3 = cv[3], c4 = cv[4];
            const uint8_t* x0 = P.xi[0].data();
            const uint8_t* x1 = P.xi[1].data();
            const uint8_t* x2 = P.xi[2].data();
            const uint8_t* x3 = P.xi[3].data();
            const uint8_t* x4 = P.xi[4].data();
            for (int k = 0; k < K; ++k) {
                int a = x0[k]*c0 + x1[k]*c1 + x2[k]*c2 + x3[k]*c3 + x4[k]*c4;
                re[k] += P.ctab[a];
                im[k] += P.stab[a];
            }
        } else {
            for (int k = 0; k < K; ++k) {
                int a = dot_mod(P, v, k);
                re[k] += P.ctab[a];
                im[k] += P.stab[a];
            }
        }
    }
    max_p = 0.0;
    sum_p2 = 0.0;
    peak_k = 0;
    for (int k = 0; k < K; ++k) {
        double p = (re[k]*re[k] + im[k]*im[k]) * invM;
        sum_p2 += 2.0 * p * p;
        if (p > max_p) { max_p = p; peak_k = k; }
    }
}

static int count_conflicts(const Precomp& P, const std::vector<int>& I) {
    std::vector<uint8_t> inI(P.N, 0);
    for (int v : I) {
        if (inI[v]) return 999999;
        inI[v] = 1;
    }
    int c = 0;
    for (int v : I) {
        for (int u : P.adj[v]) {
            if (inI[u] && u > v) ++c;
        }
    }
    return c;
}

static double compute_tv(const Precomp& P, const std::vector<double>& re,
                         const std::vector<double>& im, int M) {
    const double invM = 1.0 / (double)M;
    double tv = 0.0;
    for (int k = 0; k < P.K; ++k) {
        double p = (re[k]*re[k] + im[k]*im[k]) * invM;
        tv += 2.0 * std::abs(p - 1.0);
    }
    return tv / (double)P.N;
}

static Result run_one_restart(const Config& cfg, const Precomp& P,
                              const std::vector<int>& seed_verts,
                              int rid, uint64_t rseed) {
    std::mt19937_64 rng(rseed);
    const int N = P.N, M = cfg.M, K = P.K;
    const double invM = 1.0 / (double)M;
    const double invN = 1.0 / (double)N;

    std::vector<uint8_t> inI(N, 0);
    std::vector<int> conf_cnt(N, 0);
    std::vector<int> I;
    I.reserve(M);
    int total_conf = 0;

    auto add_v = [&](int v) {
        inI[v] = 1;
        total_conf += conf_cnt[v];
        for (int u : P.adj[v]) ++conf_cnt[u];
        I.push_back(v);
    };

    std::string init_tag = "rand_greedy";
    if (!seed_verts.empty() && (rid % 2 == 0) && (int)seed_verts.size() >= M) {
        std::vector<int> sv = seed_verts;
        if ((int)sv.size() > M) std::shuffle(sv.begin(), sv.end(), rng);
        for (int i = 0; i < M; ++i) add_v(sv[i]);
        init_tag = "seed_sub";
    } else if (!seed_verts.empty() && (rid % 3 == 1) && (int)seed_verts.size() < M) {
        for (int v : seed_verts) add_v(v);
        init_tag = "seed_grow";
    } else if (cfg.is_cap) {
        // Pure random M-subset on half of cap restarts to avoid greedy bias
        if (rid % 2 == 1) {
            std::vector<int> order(N);
            std::iota(order.begin(), order.end(), 0);
            std::shuffle(order.begin(), order.end(), rng);
            for (int i = 0; i < M; ++i) add_v(order[i]);
            init_tag = "pure_rand";
        }
    }

    if ((int)I.size() < M) {
        std::vector<int> order(N);
        std::iota(order.begin(), order.end(), 0);
        std::shuffle(order.begin(), order.end(), rng);
        for (int v : order) {
            if ((int)I.size() == M) break;
            if (!inI[v] && conf_cnt[v] == 0) add_v(v);
        }
        if ((int)I.size() < M) {
            std::vector<int> rem;
            for (int v : order) if (!inI[v]) rem.push_back(v);
            while ((int)I.size() < M) {
                int best_v = -1, best_c = 1e9;
                int tries = std::min((int)rem.size(), 96);
                for (int t = 0; t < tries; ++t) {
                    int v = rem[rng() % rem.size()];
                    if (inI[v]) continue;
                    if (conf_cnt[v] < best_c) { best_c = conf_cnt[v]; best_v = v; }
                }
                if (best_v < 0) {
                    for (int v : order) if (!inI[v]) { best_v = v; break; }
                }
                add_v(best_v);
            }
        }
    }

    std::vector<double> re(K), im(K);
    double max_p = 0.0, sum_p2 = 0.0;
    int peak_k = 0;
    recompute_dft(P, I, re, im, max_p, sum_p2, peak_k);

    Result best;
    best.tag = init_tag;
    best.min_conflicts_seen = total_conf;

    auto record_if_best = [&]() {
        if (total_conf < best.min_conflicts_seen) best.min_conflicts_seen = total_conf;
        if (cfg.is_cap) {
            if (max_p <= cfg.cap_val + 1e-9) {
                if (total_conf < best.min_conf_under_cap ||
                    (total_conf == best.min_conf_under_cap && max_p < best.best_cap_max_nz)) {
                    best.min_conf_under_cap = total_conf;
                    best.best_cap_max_nz = max_p;
                }
            }
            if (total_conf == 0) {
                if (!best.valid || max_p < best.best_max_nz) {
                    double mp2, sp2; int pk2;
                    recompute_dft(P, I, re, im, mp2, sp2, pk2);
                    max_p = mp2; sum_p2 = sp2; peak_k = pk2;
                    best.valid = true;
                    best.cap_hit = (mp2 <= cfg.cap_val + 1e-7);
                    best.best_max_nz = mp2;
                    best.best_nz_l2_over_N = sp2 * invN;
                    best.best_tv = compute_tv(P, re, im, M);
                    best.peak_k = pk2;
                    best.peak_b = P.b_shell[pk2];
                    best.peak_wH = P.w_h[pk2];
                    best.verts = I;
                }
            }
            return;
        }
        if (total_conf != 0) return;
        double nz_l2_N = sum_p2 * invN;
        double score_cur = (cfg.mode == "linf") ? (max_p + cfg.l2_tie * nz_l2_N) : nz_l2_N;
        double score_best = (cfg.mode == "linf")
            ? (best.best_max_nz + cfg.l2_tie * best.best_nz_l2_over_N)
            : best.best_nz_l2_over_N;
        if (!best.valid || score_cur < score_best) {
            double mp2, sp2; int pk2;
            recompute_dft(P, I, re, im, mp2, sp2, pk2);
            max_p = mp2; sum_p2 = sp2; peak_k = pk2;
            best.valid = true;
            best.best_max_nz = mp2;
            best.best_nz_l2_over_N = sp2 * invN;
            best.best_tv = compute_tv(P, re, im, M);
            best.peak_k = pk2;
            best.peak_b = P.b_shell[pk2];
            best.peak_wH = P.w_h[pk2];
            best.verts = I;
        }
    };
    record_if_best();

    // Schedule parameters
    const double T_start = cfg.is_cap ? 1.8 : ((cfg.mode == "linf") ? std::max(1.5, 0.08 * M) : std::max(0.5, 0.15 * sum_p2 * invN));
    const double T_end   = cfg.is_cap ? 0.02 : ((cfg.mode == "linf") ? 0.015 : 0.002);
    const double pen_lo  = cfg.is_cap ? 1.0 : ((cfg.mode == "linf") ? std::max(0.5, 0.018 * M) : std::max(0.3, 0.05 * sum_p2 * invN));
    const double pen_hi  = cfg.is_cap ? 1.0 : ((cfg.mode == "linf") ? std::max(8.0, 0.40 * M)  : std::max(3.0, 0.8 * sum_p2 * invN));

    // Dynamic penalty multiplier for cap mode & stuck-conflict recovery
    double cap_pen = 3.0;
    long long accepted = 0;

    std::uniform_real_distribution<double> u01(0.0, 1.0);
    const double* ctab = P.ctab.data();
    const double* stab = P.stab.data();
    const uint8_t* x0 = P.xi[0].data();
    const uint8_t* x1 = P.xi[1].data();
    const uint8_t* x2 = (P.d > 2) ? P.xi[2].data() : nullptr;
    const uint8_t* x3 = (P.d > 3) ? P.xi[3].data() : nullptr;
    const uint8_t* x4 = (P.d > 4) ? P.xi[4].data() : nullptr;

    for (long long it = 0; it < cfg.iters; ++it) {
        double prog = (double)it / (double)cfg.iters;
        double T = T_start * std::pow(T_end / T_start, prog);

        double pen;
        if (cfg.is_cap) {
            // Minimize total_conf + cap_pen * max(0, max_p - cap)^2? Linear + slight slope works sharply
            pen = 1.0;
            // Ramp cap_pen from 0.8 to 8.0 so SA keeps max_p <= cap while eliminating conflicts
            cap_pen = 0.8 * std::pow(10.0, prog);
        } else if (prog < 0.50) {
            // Allow tunneling with gentle ramp and periodic dips
            double s = prog / 0.50;
            pen = pen_lo * std::pow(pen_hi / pen_lo, s);
            if ((it % 25000) < 3000 && prog < 0.35) pen *= 0.35;
        } else {
            pen = pen_hi * 5.0;
        }
        bool hard_only = (!cfg.is_cap && prog >= 0.82 && total_conf == 0);

        // Choose u_out
        int out_pos = -1;
        if (total_conf > 0 && u01(rng) < (cfg.is_cap ? 0.70 : 0.55)) {
            for (int t = 0; t < 20; ++t) {
                int pos = (int)(rng() % M);
                if (conf_cnt[I[pos]] > 0) { out_pos = pos; break; }
            }
            if (out_pos < 0) out_pos = (int)(rng() % M);
        } else if ((cfg.mode == "linf" || (cfg.is_cap && max_p > cfg.cap_val)) && u01(rng) < 0.35 && peak_k >= 0) {
            int best_pos = (int)(rng() % M);
            double best_proj = -1e9;
            double pr = re[peak_k], pi = im[peak_k];
            for (int t = 0; t < 6; ++t) {
                int pos = (int)(rng() % M);
                int a = dot_mod(P, I[pos], peak_k);
                double proj = ctab[a] * pr + stab[a] * pi;
                if (proj > best_proj) { best_proj = proj; best_pos = pos; }
            }
            out_pos = best_pos;
        } else {
            out_pos = (int)(rng() % M);
        }
        int u_out = I[out_pos];

        int conf_after_rem = total_conf - conf_cnt[u_out];
        for (int w : P.adj[u_out]) --conf_cnt[w];

        int u_in = -1;
        if (hard_only) {
            // Bounded random scan (fast in multi-threaded d=5!)
            for (int t = 0; t < 384; ++t) {
                int cand = (int)(rng() % N);
                if (!inI[cand] && cand != u_out && conf_cnt[cand] == 0) { u_in = cand; break; }
            }
        } else {
            int n_try = (total_conf > 0) ? 24 : ((prog > 0.5) ? 24 : 10);
            int best_c = 1e9, best_cand = -1;
            for (int t = 0; t < n_try; ++t) {
                int cand = (int)(rng() % N);
                if (inI[cand] || cand == u_out) continue;
                int cc = conf_cnt[cand];
                if (cc == 0) { best_cand = cand; best_c = 0; break; }
                if (cc < best_c) { best_c = cc; best_cand = cand; }
            }
            if (best_cand >= 0) {
                if (!cfg.is_cap && prog < 0.40 && u01(rng) < 0.20) {
                    int cand = (int)(rng() % N);
                    while (inI[cand] || cand == u_out) cand = (int)(rng() % N);
                    u_in = cand;
                } else {
                    u_in = best_cand;
                }
            }
        }

        if (u_in < 0) {
            for (int w : P.adj[u_out]) ++conf_cnt[w];
            continue;
        }
        int new_conf = conf_after_rem + conf_cnt[u_in];
        int dconf = new_conf - total_conf;
        double pen_d = pen * (double)dconf;

        if (hard_only && dconf > 0) {
            for (int w : P.adj[u_out]) ++conf_cnt[w];
            continue;
        }
        if (!cfg.is_cap && dconf > 2 && pen_d > 15.0 * T) {
            for (int w : P.adj[u_out]) ++conf_cnt[w];
            continue;
        }

        // Exact DFT delta
        const auto& co = P.coords[u_out];
        const auto& ci = P.coords[u_in];
        double new_max_p = 0.0;
        double new_sum_p2 = 0.0;
        int new_peak_k = 0;

        auto obj_fn = [&](double mp, double sp2, int cf) -> double {
            if (cfg.is_cap) {
                double ex = std::max(0.0, mp - cfg.cap_val);
                return (double)cf + cap_pen * (ex + 0.1 * ex * ex) + 1e-4 * mp;
            }
            if (cfg.mode == "linf") return mp + cfg.l2_tie * sp2 * invN + pen * (double)cf;
            return sp2 * invN + pen * (double)cf;
        };

        double cur_E = obj_fn(max_p, sum_p2, total_conf);
        double early_stop = 1e30;
        if (cfg.mode == "linf" && !cfg.is_cap) {
            early_stop = max_p + cfg.l2_tie * sum_p2 * invN + T * 20.0 - pen_d + 1.0;
        } else if (cfg.is_cap) {
            double budget = (cur_E + T * 18.0 - (double)new_conf) / std::max(1e-6, cap_pen);
            if (budget < 0.0) {
                for (int w : P.adj[u_out]) ++conf_cnt[w];
                continue;
            }
            early_stop = cfg.cap_val + budget + 1.0;
        }

        if (P.d == 4) {
            int o0 = co[0], o1 = co[1], o2 = co[2], o3 = co[3];
            int i0 = ci[0], i1 = ci[1], i2 = ci[2], i3 = ci[3];
            if (cfg.mode == "l2") {
                for (int k = 0; k < K; ++k) {
                    int ao = x0[k]*o0 + x1[k]*o1 + x2[k]*o2 + x3[k]*o3;
                    int ai = x0[k]*i0 + x1[k]*i1 + x2[k]*i2 + x3[k]*i3;
                    double nr = re[k] + (ctab[ai] - ctab[ao]);
                    double ni = im[k] + (stab[ai] - stab[ao]);
                    double np = (nr*nr + ni*ni) * invM;
                    new_sum_p2 += 2.0 * np * np;
                    if (np > new_max_p) { new_max_p = np; new_peak_k = k; }
                }
            } else {
                for (int k = 0; k < K; ++k) {
                    int ao = x0[k]*o0 + x1[k]*o1 + x2[k]*o2 + x3[k]*o3;
                    int ai = x0[k]*i0 + x1[k]*i1 + x2[k]*i2 + x3[k]*i3;
                    double nr = re[k] + (ctab[ai] - ctab[ao]);
                    double ni = im[k] + (stab[ai] - stab[ao]);
                    double np = (nr*nr + ni*ni) * invM;
                    new_sum_p2 += 2.0 * np * np;
                    if (np > new_max_p) {
                        new_max_p = np; new_peak_k = k;
                        if (np > early_stop) goto reject;
                    }
                }
            }
        } else if (P.d == 5) {
            int o0 = co[0], o1 = co[1], o2 = co[2], o3 = co[3], o4 = co[4];
            int i0 = ci[0], i1 = ci[1], i2 = ci[2], i3 = ci[3], i4 = ci[4];
            if (cfg.mode == "l2") {
                for (int k = 0; k < K; ++k) {
                    int ao = x0[k]*o0 + x1[k]*o1 + x2[k]*o2 + x3[k]*o3 + x4[k]*o4;
                    int ai = x0[k]*i0 + x1[k]*i1 + x2[k]*i2 + x3[k]*i3 + x4[k]*i4;
                    double nr = re[k] + (ctab[ai] - ctab[ao]);
                    double ni = im[k] + (stab[ai] - stab[ao]);
                    double np = (nr*nr + ni*ni) * invM;
                    new_sum_p2 += 2.0 * np * np;
                    if (np > new_max_p) { new_max_p = np; new_peak_k = k; }
                }
            } else {
                for (int k = 0; k < K; ++k) {
                    int ao = x0[k]*o0 + x1[k]*o1 + x2[k]*o2 + x3[k]*o3 + x4[k]*o4;
                    int ai = x0[k]*i0 + x1[k]*i1 + x2[k]*i2 + x3[k]*i3 + x4[k]*i4;
                    double nr = re[k] + (ctab[ai] - ctab[ao]);
                    double ni = im[k] + (stab[ai] - stab[ao]);
                    double np = (nr*nr + ni*ni) * invM;
                    new_sum_p2 += 2.0 * np * np;
                    if (np > new_max_p) {
                        new_max_p = np; new_peak_k = k;
                        if (np > early_stop) goto reject;
                    }
                }
            }
        } else {
            for (int k = 0; k < K; ++k) {
                int ao = dot_mod(P, u_out, k);
                int ai = dot_mod(P, u_in, k);
                double nr = re[k] + (ctab[ai] - ctab[ao]);
                double ni = im[k] + (stab[ai] - stab[ao]);
                double np = (nr*nr + ni*ni) * invM;
                new_sum_p2 += 2.0 * np * np;
                if (np > new_max_p) { new_max_p = np; new_peak_k = k; }
            }
        }

        {
            double new_E = obj_fn(new_max_p, new_sum_p2, new_conf);
            double dE = new_E - cur_E;
            if (dE <= 0.0 || u01(rng) < std::exp(-dE / T)) {
                inI[u_out] = 0;
                inI[u_in] = 1;
                I[out_pos] = u_in;
                for (int w : P.adj[u_in]) ++conf_cnt[w];
                total_conf = new_conf;

                if (P.d == 4) {
                    int o0 = co[0], o1 = co[1], o2 = co[2], o3 = co[3];
                    int i0 = ci[0], i1 = ci[1], i2 = ci[2], i3 = ci[3];
                    for (int k = 0; k < K; ++k) {
                        int ao = x0[k]*o0 + x1[k]*o1 + x2[k]*o2 + x3[k]*o3;
                        int ai = x0[k]*i0 + x1[k]*i1 + x2[k]*i2 + x3[k]*i3;
                        re[k] += (ctab[ai] - ctab[ao]);
                        im[k] += (stab[ai] - stab[ao]);
                    }
                } else if (P.d == 5) {
                    int o0 = co[0], o1 = co[1], o2 = co[2], o3 = co[3], o4 = co[4];
                    int i0 = ci[0], i1 = ci[1], i2 = ci[2], i3 = ci[3], i4 = ci[4];
                    for (int k = 0; k < K; ++k) {
                        int ao = x0[k]*o0 + x1[k]*o1 + x2[k]*o2 + x3[k]*o3 + x4[k]*o4;
                        int ai = x0[k]*i0 + x1[k]*i1 + x2[k]*i2 + x3[k]*i3 + x4[k]*i4;
                        re[k] += (ctab[ai] - ctab[ao]);
                        im[k] += (stab[ai] - stab[ao]);
                    }
                } else {
                    for (int k = 0; k < K; ++k) {
                        int ao = dot_mod(P, u_out, k);
                        int ai = dot_mod(P, u_in, k);
                        re[k] += (ctab[ai] - ctab[ao]);
                        im[k] += (stab[ai] - stab[ao]);
                    }
                }
                max_p = new_max_p;
                sum_p2 = new_sum_p2;
                peak_k = new_peak_k;
                ++accepted;
                if ((accepted % 20000) == 0) recompute_dft(P, I, re, im, max_p, sum_p2, peak_k);
                record_if_best();
                if (cfg.is_cap && best.cap_hit) break; // early success!
                continue;
            }
        }
    reject:
        for (int w : P.adj[u_out]) ++conf_cnt[w];
    }

    if (best.valid) {
        int c = count_conflicts(P, best.verts);
        if (c != 0) {
            std::cerr << "BUG: saved witness had " << c << " conflicts!\n";
            std::exit(2);
        }
    }
    return best;
}

int main(int argc, char** argv) {
    if (argc < 10) {
        std::cerr << "Usage: " << argv[0] << " q d M mode(linf|l2|cap:X) restarts iters seed_file|none rng_seed out_json [threads]\n";
        return 1;
    }
    Config cfg;
    cfg.q = std::stoi(argv[1]);
    cfg.d = std::stoi(argv[2]);
    cfg.M = std::stoi(argv[3]);
    cfg.mode = argv[4];
    if (cfg.mode.rfind("cap:", 0) == 0) {
        cfg.is_cap = true;
        cfg.cap_val = std::stod(cfg.mode.substr(4));
    }
    cfg.restarts = std::stoi(argv[5]);
    cfg.iters = std::stoll(argv[6]);
    cfg.seed_file = argv[7];
    cfg.rng_seed = std::stoull(argv[8]);
    cfg.out_json = argv[9];
    if (argc >= 11) cfg.n_threads = std::stoi(argv[10]);

    Precomp P = build_precomp(cfg.q, cfg.d);
    cfg.N = P.N;
    cfg.K = P.K;
    std::vector<int> seed_verts = load_seed(cfg.seed_file, P);

    std::atomic<int> next_r(0);
    std::atomic<bool> stop_early(false);
    std::mutex mtx;
    Result global_best;

    int nt = std::max(1, std::min(cfg.n_threads, cfg.restarts));
    std::vector<std::thread> threads;
    for (int t = 0; t < nt; ++t) {
        threads.emplace_back([&]() {
            while (!stop_early.load()) {
                int rid = next_r.fetch_add(1);
                if (rid >= cfg.restarts) break;
                Result r = run_one_restart(cfg, P, seed_verts, rid, cfg.rng_seed + 1000003ULL * (uint64_t)(rid + 1));
                std::lock_guard<std::mutex> lk(mtx);
                if (r.min_conflicts_seen < global_best.min_conflicts_seen)
                    global_best.min_conflicts_seen = r.min_conflicts_seen;
                if (r.min_conf_under_cap < global_best.min_conf_under_cap) {
                    global_best.min_conf_under_cap = r.min_conf_under_cap;
                    global_best.best_cap_max_nz = r.best_cap_max_nz;
                }
                if (r.valid) {
                    if (cfg.is_cap) {
                        if (!global_best.valid || r.best_max_nz < global_best.best_max_nz) {
                            global_best = std::move(r);
                        }
                        if (global_best.cap_hit) stop_early.store(true);
                    } else {
                        double sc_r = (cfg.mode == "linf") ? (r.best_max_nz + cfg.l2_tie * r.best_nz_l2_over_N) : r.best_nz_l2_over_N;
                        double sc_g = (cfg.mode == "linf") ? (global_best.best_max_nz + cfg.l2_tie * global_best.best_nz_l2_over_N) : global_best.best_nz_l2_over_N;
                        if (!global_best.valid || sc_r < sc_g) {
                            global_best = std::move(r);
                        }
                    }
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    std::ofstream ofs(cfg.out_json);
    ofs << std::setprecision(12);
    ofs << "{\n";
    ofs << "  \"q\": " << cfg.q << ", \"d\": " << cfg.d << ", \"M\": " << cfg.M
        << ", \"mode\": \"" << cfg.mode << "\", \"restarts\": " << cfg.restarts
        << ", \"iters\": " << cfg.iters << ", \"valid\": " << (global_best.valid ? "true" : "false")
        << ", \"cap_hit\": " << (global_best.cap_hit ? "true" : "false")
        << ", \"min_conflicts_seen\": " << global_best.min_conflicts_seen
        << ", \"min_conf_under_cap\": " << global_best.min_conf_under_cap;
    if (global_best.valid) {
        ofs << ",\n  \"max_nz_phat\": " << global_best.best_max_nz
            << ", \"max_nz_over_M\": " << (global_best.best_max_nz / cfg.M)
            << ", \"nz_L2_over_N\": " << global_best.best_nz_l2_over_N
            << ", \"tv_nz\": " << global_best.best_tv
            << ", \"peak_b\": " << global_best.peak_b
            << ", \"peak_wH\": " << global_best.peak_wH
            << ", \"init_tag\": \"" << global_best.tag << "\""
            << ",\n  \"points\": [";
        for (size_t i = 0; i < global_best.verts.size(); ++i) {
            if (i) ofs << ", ";
            ofs << "[";
            const auto& cv = P.coords[global_best.verts[i]];
            for (int j = 0; j < cfg.d; ++j) {
                if (j) ofs << ",";
                ofs << (int)cv[j];
            }
            ofs << "]";
        }
        ofs << "]\n";
    } else {
        ofs << "\n";
    }
    ofs << "}\n";

    if (cfg.is_cap) {
        std::cout << "q=" << cfg.q << " d=" << cfg.d << " M=" << cfg.M << " " << cfg.mode
                  << " cap_hit=" << (global_best.cap_hit ? "YES" : "NO")
                  << " min_conf_under_cap=" << global_best.min_conf_under_cap
                  << " min_conf_any=" << global_best.min_conflicts_seen;
        if (global_best.valid)
            std::cout << " best_valid_max=" << std::fixed << std::setprecision(3) << global_best.best_max_nz;
        std::cout << "\n";
    } else if (global_best.valid) {
        std::cout << "q=" << cfg.q << " d=" << cfg.d << " M=" << cfg.M << " " << cfg.mode
                  << " max_nz=" << std::fixed << std::setprecision(3) << global_best.best_max_nz
                  << " (" << std::setprecision(4) << (global_best.best_max_nz / cfg.M) << "*M)"
                  << " nz_L2/N=" << global_best.best_nz_l2_over_N
                  << " TV=" << global_best.best_tv
                  << " peak_b=" << global_best.peak_b << " wH=" << global_best.peak_wH
                  << " init=" << global_best.tag << "\n";
    } else {
        std::cout << "q=" << cfg.q << " d=" << cfg.d << " M=" << cfg.M << " " << cfg.mode
                  << " NO_VALID_IS min_conf=" << global_best.min_conflicts_seen << "\n";
    }
    return 0;
}
