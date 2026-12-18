// Stage 20 Cycle 1 — Wedge C Fast OpenMP Tarjan-SCC + Collatz-Wielandt Catalytic Lifter
// Evaluates direct k=1,2 catalytic automata on C_7^c AND realisationCatLift on any weighted (G_conf, w)!
// Zero /tmp; compile with g++ -O3 -march=native -fopenmp -pipe; delete ELF binary before handoff.

#include <algorithm>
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

struct Triple { int u, x, v; };

// Tarjan SCC + exact Perron spectral radius + certified integer CW lower bound on small n <= 16 matrix
struct SpecRes {
    double rho;
    double cw_lb;
    std::vector<int> scc;
    std::vector<int> v_int;
};

static SpecRes eval_scc_perron(const double *M, int n) {
    // Iterative/recursive Tarjan SCC (n <= 16 -> tiny!)
    int idx = 0, top = 0;
    int disc[20], low[20], st[20];
    bool onst[20] = {};
    for (int i = 0; i < n; ++i) disc[i] = -1;
    std::vector<std::vector<int>> sccs;

    auto dfs = [&](auto &&self, int u) -> void {
        disc[u] = low[u] = idx++;
        st[top++] = u;
        onst[u] = true;
        for (int v = 0; v < n; ++v) {
            if (M[u * n + v] <= 0.0) continue;
            if (disc[v] == -1) {
                self(self, v);
                if (low[v] < low[u]) low[u] = low[v];
            } else if (onst[v]) {
                if (disc[v] < low[u]) low[u] = disc[v];
            }
        }
        if (low[u] == disc[u]) {
            std::vector<int> comp;
            while (true) {
                int w = st[--top];
                onst[w] = false;
                comp.push_back(w);
                if (w == u) break;
            }
            sccs.push_back(std::move(comp));
        }
    };
    for (int i = 0; i < n; ++i) if (disc[i] == -1) dfs(dfs, i);

    SpecRes best = {0.0, 0.0, {}, {}};
    for (auto &comp : sccs) {
        int m = (int)comp.size();
        if (m == 1) {
            double val = M[comp[0] * n + comp[0]];
            if (val > best.rho) {
                best.rho = val; best.cw_lb = val; best.scc = comp; best.v_int = {1};
            }
            continue;
        }
        // Shift submatrix A + eps*I for guaranteed primitive convergence (period-safe!)
        double A[20][20];
        double max_row = 0.0;
        for (int i = 0; i < m; ++i) {
            double rs = 0.0;
            for (int j = 0; j < m; ++j) {
                A[i][j] = M[comp[i] * n + comp[j]];
                rs += A[i][j];
            }
            if (rs > max_row) max_row = rs;
        }
        if (max_row <= best.rho) continue;
        double shift = 0.25 * max_row + 1e-6;
        double v[20], nv[20];
        for (int i = 0; i < m; ++i) v[i] = 1.0;
        for (int it = 0; it < 60; ++it) {
            double mx = 0.0;
            for (int i = 0; i < m; ++i) {
                double s = shift * v[i];
                for (int j = 0; j < m; ++j) s += A[i][j] * v[j];
                nv[i] = s;
                if (s > mx) mx = s;
            }
            if (mx <= 0.0) break;
            double inv = 1.0 / mx;
            for (int i = 0; i < m; ++i) v[i] = nv[i] * inv;
        }
        // Collatz-Wielandt lower and upper bounds on A (exact without shift!)
        double rmin = 1e300, rmax = 0.0;
        for (int i = 0; i < m; ++i) {
            double s = 0.0;
            for (int j = 0; j < m; ++j) s += A[i][j] * v[j];
            double q = (v[i] > 1e-15) ? (s / v[i]) : 0.0;
            if (q < rmin) rmin = q;
            if (q > rmax) rmax = q;
        }
        // Refine if close to best
        if (rmax > best.rho) {
            for (int it = 0; it < 200; ++it) {
                double mx = 0.0;
                for (int i = 0; i < m; ++i) {
                    double s = shift * v[i];
                    for (int j = 0; j < m; ++j) s += A[i][j] * v[j];
                    nv[i] = s; if (s > mx) mx = s;
                }
                double inv = 1.0 / mx;
                for (int i = 0; i < m; ++i) v[i] = nv[i] * inv;
            }
            rmin = 1e300; rmax = 0.0;
            for (int i = 0; i < m; ++i) {
                double s = 0.0;
                for (int j = 0; j < m; ++j) s += A[i][j] * v[j];
                double q = (v[i] > 1e-15) ? (s / v[i]) : 0.0;
                if (q < rmin) rmin = q;
                if (q > rmax) rmax = q;
            }
            double rho_est = 0.5 * (rmin + rmax);
            if (rmin > best.cw_lb) {
                best.rho = rho_est;
                // Integer CW cert scaled to 100000
                std::vector<int> vint(m);
                for (int i = 0; i < m; ++i) vint[i] = std::max(1, (int)llround(v[i] * 100000.0));
                double cw_int = 1e300;
                for (int i = 0; i < m; ++i) {
                    double s = 0.0;
                    for (int j = 0; j < m; ++j) s += A[i][j] * vint[j];
                    double q = s / vint[i];
                    if (q < cw_int) cw_int = q;
                }
                best.cw_lb = cw_int;
                best.scc = comp;
                best.v_int = std::move(vint);
            }
        }
    }
    return best;
}

static void build_graph(const std::string &name, int &n, std::vector<uint8_t> &adj) {
    std::vector<std::pair<int,int>> ed;
    if (name == "C5") { n = 5; ed = {{0,1},{1,2},{2,3},{3,4},{4,0}}; }
    else if (name == "H6") { n = 6; ed = {{0,2},{2,5},{5,4},{4,3},{3,0},{0,1}}; }
    else if (name == "T52") { n = 7; ed = {{0,1},{1,2},{2,3},{3,4},{4,0},{0,5},{5,6}}; }
    else if (name == "H8") { n = 8; ed = {{0,1},{1,2},{2,3},{3,4},{4,0},{0,5},{5,6},{2,7}}; }
    else if (name == "C7") { n = 7; for (int i = 0; i < 7; ++i) ed.push_back({i, (i+1)%7}); }
    else if (name == "C7c") {
        n = 7;
        for (int i = 0; i < 7; ++i)
            for (int j = i + 1; j < 7; ++j)
                if ((j - i) % 7 != 1 && (j - i) % 7 != 6) ed.push_back({i, j});
    } else if (name == "C7c2") {
        n = 49;
        for (int i = 0; i < 49; ++i) {
            int a1 = i / 7, b1 = i % 7;
            for (int j = i + 1; j < 49; ++j) {
                int a2 = j / 7, b2 = j % 7;
                if (((a1 - a2 + 7) % 7 != 1 && (a1 - a2 + 7) % 7 != 6) &&
                    ((b1 - b2 + 7) % 7 != 1 && (b1 - b2 + 7) % 7 != 6))
                    ed.push_back({i, j});
            }
        }
    } else if (name == "G3port") {
        n = 8;
        ed = {{0,1},{0,5},{0,6},{0,7},{2,3},{3,4},{2,4},{5,3},{5,4},{6,2},{6,4},{7,2},{7,3}};
    } else {
        fprintf(stderr, "Unknown graph: %s\n", name.c_str()); exit(1);
    }
    adj.assign(n * n, 0);
    for (auto &e : ed) { adj[e.first * n + e.second] = adj[e.second * n + e.first] = 1; }
}

static void load_graph_file(const std::string &path, int &n, std::vector<uint8_t> &adj) {
    std::ifstream fin(path);
    if (!fin) { fprintf(stderr, "Cannot open graph file: %s\n", path.c_str()); exit(1); }
    int m = 0;
    fin >> n >> m;
    adj.assign(n * n, 0);
    for (int i = 0; i < m; ++i) {
        int u, v; fin >> u >> v;
        adj[u * n + v] = adj[v * n + u] = 1;
    }
}

int main(int argc, char **argv) {
    std::string gname = "H6", hname = "H6", gfile = "", hfile = "", wcsv = "", out_json = "";
    int restarts = 256, steps = 4000, dim_root = 1;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--G" && i + 1 < argc) gname = argv[++i];
        else if (a == "--H" && i + 1 < argc) hname = argv[++i];
        else if (a == "--Gfile" && i + 1 < argc) gfile = argv[++i];
        else if (a == "--Hfile" && i + 1 < argc) hfile = argv[++i];
        else if (a == "--weights" && i + 1 < argc) wcsv = argv[++i];
        else if (a == "--restarts" && i + 1 < argc) restarts = atoi(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) steps = atoi(argv[++i]);
        else if (a == "--root" && i + 1 < argc) dim_root = atoi(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out_json = argv[++i];
    }

    int nG, nQ;
    std::vector<uint8_t> Gadj, Hadj;
    if (!gfile.empty()) load_graph_file(gfile, nG, Gadj);
    else build_graph(gname, nG, Gadj);
    if (!hfile.empty()) load_graph_file(hfile, nQ, Hadj);
    else build_graph(hname, nQ, Hadj);
    std::vector<double> Gw(nG, 1.0);
    if (!wcsv.empty()) {
        std::stringstream ss(wcsv);
        std::string tok; int idx = 0;
        while (std::getline(ss, tok, ',') && idx < nG) Gw[idx++] = atof(tok.c_str());
    }

    // Build Hc_close, H_close, G_close
    std::vector<uint8_t> Hc_close(nQ * nQ, 1), H_close(nQ * nQ, 0), G_close(nG * nG, 0);
    for (int i = 0; i < nQ; ++i)
        for (int j = 0; j < nQ; ++j) {
            if (i != j && Hadj[i * nQ + j]) Hc_close[i * nQ + j] = 0;
            if (i == j || Hadj[i * nQ + j]) H_close[i * nQ + j] = 1;
        }
    for (int i = 0; i < nG; ++i)
        for (int j = 0; j < nG; ++j)
            if (i == j || Gadj[i * nG + j]) G_close[i * nG + j] = 1;

    std::vector<Triple> trips;
    for (int u = 0; u < nQ; ++u)
        for (int x = 0; x < nG; ++x)
            if (Gw[x] > 0.0)
                for (int v = 0; v < nQ; ++v) trips.push_back({u, x, v});
    int N = (int)trips.size();
    int W64 = (N + 63) / 64;
    std::vector<uint64_t> conf((size_t)N * W64, 0ULL);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            if (Hc_close[trips[i].u * nQ + trips[j].u] &&
                G_close[trips[i].x * nG + trips[j].x] &&
                H_close[trips[i].v * nQ + trips[j].v]) {
                conf[(size_t)i * W64 + (j >> 6)] |= (1ULL << (j & 63));
            }
        }
    }

    SpecRes global_best = {0.0, 0.0, {}, {}};
    std::vector<int> global_E;
    std::vector<double> global_M(nQ * nQ, 0.0);

    #pragma omp parallel num_threads(8)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(20260701ULL + tid * 999983ULL);
        SpecRes loc_best = {0.0, 0.0, {}, {}};
        std::vector<int> loc_E;
        std::vector<double> loc_M(nQ * nQ, 0.0);

        std::vector<uint64_t> Smask(W64), Nmask(W64), Cmask(W64);
        std::vector<int> order(N), rem, cands;
        for (int i = 0; i < N; ++i) order[i] = i;

        #pragma omp for schedule(dynamic, 4)
        for (int rs = 0; rs < restarts; ++rs) {
            // Greedy randomized init (weighted bias half the time)
            if (rs % 2 == 0) {
                std::vector<std::pair<double,int>> sc(N);
                for (int i = 0; i < N; ++i) sc[i] = {-(Gw[trips[i].x] * (0.4 + 0.6 * (rng() & 0xFFFF) / 65535.0)), i};
                std::sort(sc.begin(), sc.end());
                for (int i = 0; i < N; ++i) order[i] = sc[i].second;
            } else {
                std::shuffle(order.begin(), order.end(), rng);
            }

            std::fill(Smask.begin(), Smask.end(), 0ULL);
            double M[400] = {};
            for (int idx : order) {
                bool ok = true;
                const uint64_t *ci = &conf[(size_t)idx * W64];
                for (int w = 0; w < W64; ++w) if (ci[w] & Smask[w]) { ok = false; break; }
                if (ok) {
                    Smask[idx >> 6] |= (1ULL << (idx & 63));
                    M[trips[idx].u * nQ + trips[idx].v] += Gw[trips[idx].x];
                }
            }
            auto cur = eval_scc_perron(M, nQ);
            double cur_rho = cur.rho;
            if (cur.cw_lb > loc_best.cw_lb) {
                loc_best = cur;
                loc_E.clear();
                for (int i = 0; i < N; ++i) if ((Smask[i >> 6] >> (i & 63)) & 1ULL) loc_E.push_back(i);
                for (int i = 0; i < nQ * nQ; ++i) loc_M[i] = M[i];
            }

            for (int st = 0; st < steps; ++st) {
                int idx = (int)(rng() % N);
                if ((Smask[idx >> 6] >> (idx & 63)) & 1ULL) continue;
                const uint64_t *ci = &conf[(size_t)idx * W64];
                int cnt = 0;
                for (int w = 0; w < W64; ++w) cnt += __builtin_popcountll(ci[w] & Smask[w]);
                if (cnt > 2) continue;

                rem.clear();
                for (int w = 0; w < W64; ++w) {
                    uint64_t bm = ci[w] & Smask[w];
                    Nmask[w] = Smask[w] & ~bm;
                    while (bm) {
                        int b = (w << 6) + __builtin_ctzll(bm);
                        rem.push_back(b);
                        bm &= bm - 1;
                    }
                }
                Nmask[idx >> 6] |= (1ULL << (idx & 63));

                // Collect candidate newly freed neighbors
                std::fill(Cmask.begin(), Cmask.end(), 0ULL);
                for (int b : rem) {
                    const uint64_t *cb = &conf[(size_t)b * W64];
                    for (int w = 0; w < W64; ++w) Cmask[w] |= cb[w];
                }
                cands.clear();
                for (int w = 0; w < W64; ++w) {
                    uint64_t cm = Cmask[w] & ~Nmask[w];
                    while (cm) {
                        int c = (w << 6) + __builtin_ctzll(cm);
                        bool free_ok = true;
                        const uint64_t *cc = &conf[(size_t)c * W64];
                        for (int w2 = 0; w2 < W64; ++w2) if (cc[w2] & Nmask[w2]) { free_ok = false; break; }
                        if (free_ok) cands.push_back(c);
                        cm &= cm - 1;
                    }
                }
                if (cands.size() > 1) {
                    std::sort(cands.begin(), cands.end(), [&](int a, int b) {
                        return Gw[trips[a].x] > Gw[trips[b].x];
                    });
                }
                double NM[400];
                memcpy(NM, M, nQ * nQ * sizeof(double));
                for (int b : rem) NM[trips[b].u * nQ + trips[b].v] -= Gw[trips[b].x];
                NM[trips[idx].u * nQ + trips[idx].v] += Gw[trips[idx].x];
                for (int c : cands) {
                    bool free_ok = true;
                    const uint64_t *cc = &conf[(size_t)c * W64];
                    for (int w2 = 0; w2 < W64; ++w2) if (cc[w2] & Nmask[w2]) { free_ok = false; break; }
                    if (free_ok) {
                        Nmask[c >> 6] |= (1ULL << (c & 63));
                        NM[trips[c].u * nQ + trips[c].v] += Gw[trips[c].x];
                    }
                }
                auto nr = eval_scc_perron(NM, nQ);
                double T = 0.015 * cur_rho * (1.0 - (double)st / steps) + 1e-12;
                double diff = nr.rho - cur_rho;
                if (diff >= -1e-12 || (diff > -0.05 * cur_rho && ((double)(rng() & 0xFFFFFF) / 16777216.0) < exp(diff / T))) {
                    Smask.swap(Nmask);
                    memcpy(M, NM, nQ * nQ * sizeof(double));
                    cur_rho = nr.rho;
                    if (nr.cw_lb > loc_best.cw_lb + 1e-12) {
                        loc_best = nr;
                        loc_E.clear();
                        for (int i = 0; i < N; ++i) if ((Smask[i >> 6] >> (i & 63)) & 1ULL) loc_E.push_back(i);
                        for (int i = 0; i < nQ * nQ; ++i) loc_M[i] = M[i];
                    }
                }
            }
        }
        #pragma omp critical
        {
            if (loc_best.cw_lb > global_best.cw_lb) {
                global_best = loc_best;
                global_E = loc_E;
                global_M = loc_M;
            }
        }
    }

    // Independent soundness check!
    for (size_t i = 0; i < global_E.size(); ++i) {
        auto &t1 = trips[global_E[i]];
        for (size_t j = i + 1; j < global_E.size(); ++j) {
            auto &t2 = trips[global_E[j]];
            if (Hc_close[t1.u * nQ + t2.u] && G_close[t1.x * nG + t2.x] && H_close[t1.v * nQ + t2.v]) {
                fprintf(stderr, "FATAL: SOUNDNESS VIOLATION!\n"); exit(1);
            }
        }
    }
    double r_root = pow(global_best.rho, 1.0 / dim_root);
    double cw_root = pow(global_best.cw_lb, 1.0 / dim_root);
    printf("[CAT-FAST] G=%s H=%s | |E|=%zu | scc=%zu | rho=%.9f (root_%d=%.9f) | cw_lb=%.9f (cw_root=%.9f)\n",
           gname.c_str(), hname.c_str(), global_E.size(), global_best.scc.size(),
           global_best.rho, dim_root, r_root, global_best.cw_lb, cw_root);
    fflush(stdout);

    if (!out_json.empty()) {
        std::ofstream fout(out_json);
        fout << "{\n  \"G\": \"" << gname << "\", \"H\": \"" << hname << "\", \"dim_root\": " << dim_root << ",\n";
        fout << "  \"rho\": " << global_best.rho << ", \"rho_root\": " << r_root << ",\n";
        fout << "  \"cw_lb\": " << global_best.cw_lb << ", \"cw_root\": " << cw_root << ",\n";
        fout << "  \"scc\": [";
        for (size_t i = 0; i < global_best.scc.size(); ++i) fout << (i?",":"") << global_best.scc[i];
        fout << "],\n  \"v_int\": [";
        for (size_t i = 0; i < global_best.v_int.size(); ++i) fout << (i?",":"") << global_best.v_int[i];
        fout << "],\n  \"E\": [";
        for (size_t i = 0; i < global_E.size(); ++i) {
            auto &t = trips[global_E[i]];
            fout << (i?",":"") << "[" << t.u << "," << t.x << "," << t.v << "]";
        }
        fout << "]\n}\n";
    }
    return 0;
}
