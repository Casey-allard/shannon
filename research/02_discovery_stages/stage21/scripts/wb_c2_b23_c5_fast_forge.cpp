// Stage 21 Cycle 2 - Strike B2-3: Multi-Threaded C++ (2,1)-Gain Forge on C_5 x C_7^3 & C_5 x C_7^4
// Targets exact asymmetric baseR5 AND s15_p0 linear lifts (with exact -61,312 * d_{23} gradient!)
//   - C_5 x C_7^3 (1,715v): baseR5 > 12,143 (b-d23 >= 5 => 12,151) OR s15 > 1,643,048,719 (b=4,d23=0 => 1,643,110,031!)
//   - C_5 x C_7^4 (12,005v): baseR5 > 39,676 (b-d23 >= 6 => 39,684+) OR s15 > 5,357,559,836 (b=6,d23=1 => 5,357,621,148 / b=5,d23=0 => 5,357,682,460!)
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <string>
#include <thread>
#include <vector>

static int ipow(int b, int e) { int r = 1; while (e--) r *= b; return r; }

int main(int argc, char **argv) {
    if (argc < 6) {
        std::cerr << "Usage: " << argv[0] << " <d: 3 or 4> <mode: b5|s15|bal> <n_threads> <steps_per_thread> <out_path> [seed_file]\n";
        return 1;
    }
    int d = std::stoi(argv[1]);
    std::string mode = argv[2];
    int n_threads = std::stoi(argv[3]);
    int64_t steps_per_thread = std::stoll(argv[4]);
    std::string out_path = argv[5];
    std::string seed_path = (argc >= 7) ? argv[6] : "";

    const int Nd = ipow(7, d);
    const int N = 5 * Nd;

    // Decode coordinates
    std::vector<std::vector<int>> coords(Nd, std::vector<int>(d));
    for (int i = 0; i < Nd; ++i) {
        int x = i;
        for (int k = 0; k < d; ++k) { coords[i][k] = x % 7; x /= 7; }
    }
    auto encode = [&](const std::vector<int> &c) {
        int idx = 0, p = 1;
        for (int k = 0; k < d; ++k) { idx += c[k] * p; p *= 7; }
        return idx;
    };

    // Build closed neighbors in C_7^d (size 3^d)
    const int M3 = ipow(3, d);
    std::vector<std::vector<int>> c_nbrs(Nd);
    for (int i = 0; i < Nd; ++i) {
        c_nbrs[i].reserve(M3);
        std::vector<int> nb(d);
        for (int m = 0; m < M3; ++m) {
            int t = m;
            for (int k = 0; k < d; ++k) {
                int delta = (t % 3) - 1; t /= 3;
                nb[k] = (coords[i][k] + delta + 7) % 7;
            }
            c_nbrs[i].push_back(encode(nb));
        }
    }

    // Build adjacency list of C_5 x C_7^d (vertex id = h * Nd + v)
    std::vector<std::vector<int>> adj(N);
    for (int h = 0; h < 5; ++h) {
        int hs[3] = { h, (h + 1) % 5, (h + 4) % 5 };
        for (int v = 0; v < Nd; ++v) {
            int id = h * Nd + v;
            adj[id].reserve(3 * M3 - 1);
            for (int hi : hs) {
                for (int u : c_nbrs[v]) {
                    int jd = hi * Nd + u;
                    if (jd != id) adj[id].push_back(jd);
                }
            }
        }
    }

    // Exact linear weights
    const int64_t W_B5[5]  = { 359, 341, 8, 8, 26 };
    const int64_t W_S15[5] = { 46990439, 41253285, 2504616, 2504616, 8180458 };

    // Optional seed vertices (each line: h v_idx)
    std::vector<int> seed_verts;
    if (!seed_path.empty()) {
        std::ifstream fs(seed_path);
        int h, v;
        while (fs >> h >> v) seed_verts.push_back(h * Nd + v);
        std::cout << "Loaded " << seed_verts.size() << " seed vertices from " << seed_path << std::endl;
    }

    std::mutex best_mtx;
    int64_t g_best_b5 = 0;
    int64_t g_best_s15 = 0;
    std::vector<int> g_best_b5_S, g_best_s15_S;

    auto worker = [&](int tid) {
        std::mt19937_64 rng(0x9e3779b97f4a7c15ULL * (tid + 1) + (d == 4 ? 44444ULL : 33333ULL));
        // Diverse weight schedules per island to avoid local traps!
        // Note: balanced gradient (M, (M+t)/2, t, t, (M+t)/2) has zero trivial collapse,
        // and we also perturb ratio of w2,w3 vs w1,w4 to explore BOTH b-d23 upward AND d23 downward!
        int64_t W[5];
        double T_scale = 1.0;
        if (mode == "b5") {
            // Exact baseR5 or balanced gradient variant
            if (tid % 4 == 0) {
                for (int h = 0; h < 5; ++h) W[h] = W_B5[h];
                T_scale = 20.0;
            } else if (tid % 4 == 1) {
                // Balanced gradient (367, 195, 23, 23, 195) -> maximizes b - d23 directly!
                int64_t t = 16 + (tid % 5) * 6;
                int64_t M = 360;
                W[0] = M; W[1] = (M + t) / 2; W[2] = t; W[3] = t; W[4] = (M + t) / 2;
                T_scale = 24.0;
            } else if (tid % 4 == 2) {
                // Slight d23 preference (helps push d23 down at fixed b-d23!)
                int64_t M = 4000, t = 240;
                W[0] = M; W[1] = 2116; W[2] = t; W[3] = t; W[4] = 2116; // w1+w4 - w0 = 232 < t=240!
                T_scale = 250.0;
            } else {
                // Slight b preference (explores higher b -> then polish!)
                int64_t M = 4000, t = 240;
                W[0] = M; W[1] = 2124; W[2] = t; W[3] = t; W[4] = 2124; // w1+w4 - w0 = 248 > t=240!
                T_scale = 250.0;
            }
        } else if (mode == "s15") {
            // Exact s15_p0 weights (scaled down by /1000 so float exp is clean, preserving -61.312 * d23!)
            if (tid % 2 == 0) {
                for (int h = 0; h < 5; ++h) W[h] = W_S15[h];
                T_scale = 2500000.0;
            } else {
                // Balanced s15 variant preserving exact -61312 * d23 penalty!
                // w0 = 46990439, w1 = w4 = 24716872 (sum 49433744), w2 = w3 = 2504616!
                W[0] = 46990439; W[1] = 24716872; W[2] = 2504616; W[3] = 2504616; W[4] = 24716871;
                T_scale = 2500000.0;
            }
        } else {
            // Balanced gradient specifically pushing d23 -> 0 and b-d23 -> max!
            int64_t M = 10000;
            int64_t t = 500 + (tid % 4) * 200;
            int64_t bias = ((tid / 4) % 3 - 1) * 4; // -4, 0, +4
            W[0] = M; W[1] = (M + t) / 2 + bias; W[2] = t; W[3] = t; W[4] = (M + t) / 2 + bias;
            T_scale = 600.0;
        }

        std::vector<uint8_t> inS(N, 0);
        std::vector<int> blk(N, 0);
        std::vector<int> S; S.reserve(512);
        std::vector<int> pos(N, -1);
        int cnt[5] = {0,0,0,0,0};
        int64_t curW = 0;

        auto add_v = [&](int id) {
            if (inS[id] || blk[id] != 0) return;
            inS[id] = 1;
            pos[id] = (int)S.size();
            S.push_back(id);
            int h = id / Nd;
            cnt[h]++;
            curW += W[h];
            for (int nb : adj[id]) blk[nb]++;
        };
        auto rem_v = [&](int id) {
            if (!inS[id]) return;
            inS[id] = 0;
            int idx = pos[id];
            int last = S.back();
            S[idx] = last;
            pos[last] = idx;
            S.pop_back();
            pos[id] = -1;
            int h = id / Nd;
            cnt[h]--;
            curW -= W[h];
            for (int nb : adj[id]) blk[nb]--;
        };

        auto check_record = [&]() {
            // Evaluate BOTH exact baseR5 and exact s15 across ALL 5 cyclic rotations & 2 reflections of C_5!!
            // Wait: because C_5 is vertex-transitive & dihedral, ANY C_5 IS can be rotated/reflected!
            int64_t best_b5_here = 0, best_s15_here = 0;
            int best_b5_rot = 0, best_b5_rev = 0;
            int best_s15_rot = 0, best_s15_rev = 0;
            for (int rev = 0; rev < 2; ++rev) {
                for (int rot = 0; rot < 5; ++rot) {
                    int64_t vb = 0, vs = 0;
                    for (int h = 0; h < 5; ++h) {
                        int src = rev ? ((5 - h + rot) % 5) : ((h + rot) % 5);
                        vb += W_B5[h] * cnt[src];
                        vs += W_S15[h] * cnt[src];
                    }
                    if (vb > best_b5_here) { best_b5_here = vb; best_b5_rot = rot; best_b5_rev = rev; }
                    if (vs > best_s15_here) { best_s15_here = vs; best_s15_rot = rot; best_s15_rev = rev; }
                }
            }
            auto remap_S = [&](int rot, int rev) {
                std::vector<int> out; out.reserve(S.size());
                int inv_map[5];
                for (int h = 0; h < 5; ++h) {
                    int src = rev ? ((5 - h + rot) % 5) : ((h + rot) % 5);
                    inv_map[src] = h;
                }
                for (int id : S) out.push_back(inv_map[id / Nd] * Nd + (id % Nd));
                return out;
            };
            if (best_b5_here > g_best_b5 || best_s15_here > g_best_s15) {
                std::lock_guard<std::mutex> lk(best_mtx);
                if (best_b5_here > g_best_b5) {
                    g_best_b5 = best_b5_here;
                    g_best_b5_S = remap_S(best_b5_rot, best_b5_rev);
                    int rc[5] = {0,0,0,0,0};
                    for (int id : g_best_b5_S) rc[id / Nd]++;
                    std::cout << "[tid=" << tid << " NEW BEST B5=" << g_best_b5 << "] counts=["
                              << rc[0]<<","<<rc[1]<<","<<rc[2]<<","<<rc[3]<<","<<rc[4]<<"] s15=" << best_s15_here << std::endl;
                }
                if (best_s15_here > g_best_s15) {
                    g_best_s15 = best_s15_here;
                    g_best_s15_S = remap_S(best_s15_rot, best_s15_rev);
                    int rc[5] = {0,0,0,0,0};
                    for (int id : g_best_s15_S) rc[id / Nd]++;
                    std::cout << "[tid=" << tid << " NEW BEST S15=" << g_best_s15 << "] counts=["
                              << rc[0]<<","<<rc[1]<<","<<rc[2]<<","<<rc[3]<<","<<rc[4]<<"] b5=" << best_b5_here << std::endl;
                }
            }
        };

        std::vector<int> perm(N);
        std::iota(perm.begin(), perm.end(), 0);
        std::vector<int> cands; cands.reserve(512);
        std::vector<int> added; added.reserve(64);

        const int n_restarts = 16;
        const int64_t steps_r = steps_per_thread / n_restarts;

        for (int r = 0; r < n_restarts; ++r) {
            std::fill(inS.begin(), inS.end(), 0);
            std::fill(blk.begin(), blk.end(), 0);
            std::fill(pos.begin(), pos.end(), -1);
            S.clear(); curW = 0;
            for (int h = 0; h < 5; ++h) cnt[h] = 0;

            // Half restarts from seed (perturbed 15-35%), half cold random!
            if (!seed_verts.empty() && (r % 2 == 0)) {
                for (int id : seed_verts) add_v(id);
                if (r > 0) {
                    int kdrop = std::max(1, (int)(S.size() * (0.12 + 0.25 * ((double)(rng() % 1000) / 1000.0))));
                    for (int k = 0; k < kdrop && !S.empty(); ++k) rem_v(S[rng() % S.size()]);
                }
            }
            std::shuffle(perm.begin(), perm.end(), rng);
            for (int id : perm) if (!inS[id] && blk[id] == 0) add_v(id);
            check_record();

            double T0 = T_scale * 2.5;
            double T1 = T_scale * 0.015;
            double log_r = std::log(T1 / T0);

            for (int64_t step = 0; step < steps_r; ++step) {
                double T = T0 * std::exp(log_r * ((double)step / (double)steps_r));
                int v = (int)(rng() % N);
                if (inS[v]) continue;
                if (blk[v] == 0) { add_v(v); check_record(); continue; }

                int conf[6]; int nc = 0; int64_t loss = 0;
                bool skip = false;
                for (int u : adj[v]) {
                    if (inS[u]) {
                        if (nc >= 3) { skip = true; break; }
                        conf[nc++] = u;
                        loss += W[u / Nd];
                    }
                }
                if (skip) continue;

                int64_t oldW = curW;
                for (int i = 0; i < nc; ++i) rem_v(conf[i]);
                add_v(v);
                cands.clear(); added.clear();
                for (int i = 0; i < nc; ++i) {
                    for (int nb : adj[conf[i]]) {
                        if (!inS[nb] && blk[nb] == 0) cands.push_back(nb);
                    }
                }
                if (!cands.empty()) {
                    std::sort(cands.begin(), cands.end(), [&](int a, int b) { return W[a / Nd] > W[b / Nd]; });
                    for (int c : cands) {
                        if (!inS[c] && blk[c] == 0) { add_v(c); added.push_back(c); }
                    }
                }
                int64_t net = curW - oldW;
                if (net >= 0 || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((double)net / T)) {
                    if (net >= 0) check_record();
                } else {
                    for (int a : added) rem_v(a);
                    rem_v(v);
                    for (int i = 0; i < nc; ++i) add_v(conf[i]);
                }
            }
            check_record();
        }
    };

    std::vector<std::thread> ths;
    for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker, t);
    for (auto &th : ths) th.join();

    // Verify 0 conflicts on both best sets before writing!
    auto verify_set = [&](const std::vector<int> &S) {
        for (size_t i = 0; i < S.size(); ++i) {
            int hi = S[i] / Nd, vi = S[i] % Nd;
            for (size_t j = i + 1; j < S.size(); ++j) {
                int hj = S[j] / Nd, vj = S[j] % Nd;
                int dh = (hi - hj + 5) % 5;
                bool h_adj = (dh == 0 || dh == 1 || dh == 4);
                if (!h_adj) continue;
                bool c_adj = true;
                for (int k = 0; k < d; ++k) {
                    int dk = (coords[vi][k] - coords[vj][k] + 7) % 7;
                    if (dk != 0 && dk != 1 && dk != 6) { c_adj = false; break; }
                }
                if (c_adj) { std::cerr << "CONFLICT!\n"; std::exit(2); }
            }
        }
    };
    verify_set(g_best_b5_S);
    verify_set(g_best_s15_S);

    std::ofstream fout(out_path);
    fout << "BEST_B5 " << g_best_b5 << " " << g_best_b5_S.size() << "\n";
    for (int id : g_best_b5_S) {
        fout << (id / Nd);
        for (int k = 0; k < d; ++k) fout << " " << coords[id % Nd][k];
        fout << "\n";
    }
    fout << "BEST_S15 " << g_best_s15 << " " << g_best_s15_S.size() << "\n";
    for (int id : g_best_s15_S) {
        fout << (id / Nd);
        for (int k = 0; k < d; ++k) fout << " " << coords[id % Nd][k];
        fout << "\n";
    }
    fout.close();
    std::cout << "DONE d=" << d << " mode=" << mode << ": BEST_B5=" << g_best_b5 << " BEST_S15=" << g_best_s15 << " -> " << out_path << std::endl;
    return 0;
}
