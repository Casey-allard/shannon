#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Canonical Fixed-Cardinality Superfluid Min-Conflict Tabu in K_{7/2} Pure Function-Graph Space on C_7^6!
  - Base space: C_7^5 (N = 16,807 vertices, deg = 242, adj table = 7.75 MiB L3-resident!)
  - Geometrically BANS all 5+1 stacked product traps (1,109 has 32 tripletons + 335 doubletons on ax=5,
    and 12 doubletons on ax=0..4 — impossible for a pure function graph!).
  - Seeded from decoded_coset_d6_k1_M1092.txt (ax=2: 1,050 singletons, 42 doubletons -> drop doubletons -> 1,050v!)
  - Climbs M = 1080 -> 1085 -> 1090 -> 1092 -> 1095 -> 1100 -> 1105 -> 1110!
"""
import json
import os
import subprocess
import time
from collections import Counter

CPP_D6_FUNC = r"""
#include <bits/stdc++.h>
using namespace std;

struct RNG {
    uint64_t s;
    RNG(uint64_t seed) : s(seed) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline int rint(int n) { return (int)(next() % (uint64_t)n); }
};

static const int N5 = 16807;
static const int DEG5 = 242;
uint16_t adj5[N5][DEG5];
uint8_t coord5[N5][5];
uint8_t CMASK[7];

void init_c7_5() {
    for (int c = 0; c < 7; c++) {
        CMASK[c] = (uint8_t)((1 << c) | (1 << ((c + 1) % 7)) | (1 << ((c + 6) % 7)));
    }
    int p7[5] = {1, 7, 49, 343, 2401};
    for (int i = 0; i < N5; i++) {
        int tmp = i;
        for (int k = 0; k < 5; k++) { coord5[i][k] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    int deltas[DEG5][5];
    int dc = 0;
    for (int m = 0; m < 243; m++) {
        int tmp = m;
        int dt[5]; bool nz = false;
        for (int k = 0; k < 5; k++) { dt[k] = (tmp % 3) - 1; if (dt[k]) nz = true; tmp /= 3; }
        if (nz) { for (int k = 0; k < 5; k++) deltas[dc][k] = dt[k]; dc++; }
    }
    for (int i = 0; i < N5; i++) {
        for (int d = 0; d < DEG5; d++) {
            int j = 0;
            for (int k = 0; k < 5; k++) {
                int c = (int)coord5[i][k] + deltas[d][k];
                if (c < 0) c += 7;
                else if (c >= 7) c -= 7;
                j += c * p7[k];
            }
            adj5[i][d] = (uint16_t)j;
        }
    }
}

inline bool is_adj5(int u, int v) {
    if (u == v) return false;
    for (int k = 0; k < 5; k++) {
        int d = (int)coord5[u][k] - (int)coord5[v][k];
        if (d < 0) d += 7;
        if (d > 1 && d < 6) return false;
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 6) {
        cerr << "Usage: seed_path out_prefix n_threads sec_per_step start_M [target_M]\n";
        return 1;
    }
    init_c7_5();
    string seed_path = argv[1];
    string out_prefix = argv[2];
    int n_threads = stoi(argv[3]);
    int ms_per_M = stoi(argv[4]);
    int start_M = stoi(argv[5]);
    int target_M = (argc >= 7) ? stoi(argv[6]) : 1110;

    int p7[5] = {1, 7, 49, 343, 2401};
    vector<int8_t> cur_seed(N5, -1);
    int cur_seed_cnt = 0;
    {
        ifstream fin(seed_path);
        int x0, x1, x2, x3, x4, c;
        while (fin >> x0 >> x1 >> x2 >> x3 >> x4 >> c) {
            int idx = x0 + 7*x1 + 49*x2 + 343*x3 + 2401*x4;
            if (cur_seed[idx] < 0) { cur_seed[idx] = (int8_t)c; cur_seed_cnt++; }
        }
    }
    cout << "Loaded pure-func d=6 seed: " << cur_seed_cnt << " vertices." << endl;

    // First greedy-refill seed to see where pure greedy lands
    vector<uint16_t> bc0(N5 * 7, 0);
    for (int i = 0; i < N5; i++) {
        if (cur_seed[i] >= 0) {
            int c = cur_seed[i], c1 = (c+1)%7, c2 = (c+6)%7;
            for (int k = 0; k < DEG5; k++) {
                int v = adj5[i][k];
                bc0[v*7+c]++; bc0[v*7+c1]++; bc0[v*7+c2]++;
            }
        }
    }
    for (int i = 0; i < N5; i++) {
        if (cur_seed[i] < 0) {
            for (int c = 0; c < 7; c++) {
                if (bc0[i*7+c] == 0) {
                    cur_seed[i] = (int8_t)c; cur_seed_cnt++;
                    int c1 = (c+1)%7, c2 = (c+6)%7;
                    for (int k = 0; k < DEG5; k++) {
                        int v = adj5[i][k];
                        bc0[v*7+c]++; bc0[v*7+c1]++; bc0[v*7+c2]++;
                    }
                    break;
                }
            }
        }
    }
    cout << "After free greedy refill: " << cur_seed_cnt << " vertices (0 conflicts)." << endl;

    // Ascent loop M = max(start_M, cur_seed_cnt + 1) ... target_M!
    // Step by +2 while easy, then +1 when close!
    int M = max(start_M, cur_seed_cnt + 1);
    while (M <= target_M) {
        auto t0 = chrono::steady_clock::now();
        atomic<int> global_min_E(1000000000);
        atomic<bool> stop_flag(false);
        atomic<long long> total_steps(0);
        mutex mtx;
        vector<int8_t> best_col(N5, -1);

        // Give more time at harder M >= 1090
        int cur_ms = (M >= 1090) ? (ms_per_M * 2) : ms_per_M;

        vector<thread> threads;
        for (int tid = 0; tid < n_threads; tid++) {
            threads.emplace_back([&, tid]() {
                RNG rng(0x9e3779b97f4a7c15ULL * (tid + 1) + (uint64_t)M * 1000003ULL);
                vector<int8_t> col(N5, -1);
                vector<uint16_t> bcnt(N5 * 7, 0);
                vector<int> tabu_add(N5, 0), tabu_rem(N5, 0), tabu_col(N5 * 7, 0);
                vector<int> in_conf;
                vector<pair<int, int>> cands;
                vector<int> cand_b;
                in_conf.reserve(1024);
                cands.reserve(4096);
                cand_b.reserve(4096);

                auto add_vc = [&](int u, int c, int& E) {
                    E += bcnt[u * 7 + c];
                    col[u] = (int8_t)c;
                    int c0 = c, c1 = (c + 1) % 7, c2 = (c + 6) % 7;
                    for (int k = 0; k < DEG5; k++) {
                        int v = adj5[u][k];
                        bcnt[v * 7 + c0]++; bcnt[v * 7 + c1]++; bcnt[v * 7 + c2]++;
                    }
                };
                auto rem_v = [&](int u, int& E) {
                    int c = col[u];
                    E -= bcnt[u * 7 + c];
                    col[u] = -1;
                    int c0 = c, c1 = (c + 1) % 7, c2 = (c + 6) % 7;
                    for (int k = 0; k < DEG5; k++) {
                        int v = adj5[u][k];
                        bcnt[v * 7 + c0]--; bcnt[v * 7 + c1]--; bcnt[v * 7 + c2]--;
                    }
                };

                long long lsteps = 0;
                while (!stop_flag.load(memory_order_relaxed)) {
                    auto now0 = chrono::steady_clock::now();
                    if (chrono::duration_cast<chrono::milliseconds>(now0 - t0).count() >= cur_ms) {
                        stop_flag.store(true);
                        break;
                    }
                    // Initialize from cur_seed + random perturbation!
                    fill(col.begin(), col.end(), -1);
                    fill(bcnt.begin(), bcnt.end(), 0);
                    fill(tabu_add.begin(), tabu_add.end(), 0);
                    fill(tabu_rem.begin(), tabu_rem.end(), 0);
                    fill(tabu_col.begin(), tabu_col.end(), 0);
                    int E = 0, cur_m = 0;
                    for (int i = 0; i < N5 && cur_m < M; i++) {
                        if (cur_seed[i] >= 0) { add_vc(i, cur_seed[i], E); cur_m++; }
                    }
                    // Small perturbation on odd threads for basin diversity
                    if (tid % 2 == 1) {
                        int nd = 2 + rng.rint(10);
                        for (int k = 0; k < nd && cur_m > 0; k++) {
                            int u = rng.rint(N5);
                            while (col[u] < 0) u = rng.rint(N5);
                            rem_v(u, E); cur_m--;
                        }
                    }
                    // Fill up to EXACT M via min-conflict insert
                    while (cur_m < M) {
                        int bu = -1, bc = 0, bb = 1e9;
                        for (int s = 0; s < 512; s++) {
                            int u = rng.rint(N5);
                            if (col[u] >= 0) continue;
                            for (int c = 0; c < 7; c++) {
                                int b = bcnt[u * 7 + c];
                                if (b < bb) { bb = b; bu = u; bc = c; if (b == 0) break; }
                            }
                            if (bb == 0) break;
                        }
                        if (bu < 0) { for (int u = 0; u < N5; u++) if (col[u] < 0) { bu = u; bc = rng.rint(7); break; } }
                        add_vc(bu, bc, E); cur_m++;
                    }

                    int best_local_E = E;
                    int no_imp = 0;
                    for (int step = 1; no_imp < 8000 && !stop_flag.load(memory_order_relaxed); step++) {
                        lsteps++;
                        if ((step & 63) == 0) {
                            auto nw = chrono::steady_clock::now();
                            if (chrono::duration_cast<chrono::milliseconds>(nw - t0).count() >= cur_ms) {
                                stop_flag.store(true);
                                break;
                            }
                        }
                        if (E < best_local_E) { best_local_E = E; no_imp = 0; }
                        else no_imp++;

                        if (E < global_min_E.load(memory_order_relaxed)) {
                            lock_guard<mutex> lk(mtx);
                            if (E < global_min_E.load()) {
                                global_min_E.store(E);
                                best_col = col;
                                if (E == 0) { stop_flag.store(true); break; }
                            }
                        }
                        if (E == 0) break;

                        in_conf.clear();
                        for (int u = 0; u < N5; u++) {
                            if (col[u] >= 0 && bcnt[u * 7 + col[u]] > 0) in_conf.push_back(u);
                        }
                        if (in_conf.empty()) break;

                        int best_type = -1, best_u = -1, best_v = -1, best_c = -1, best_de = 1e9, tie_cnt = 0;

                        // (A) Recolor moves on all conflicted vertices
                        for (int u : in_conf) {
                            int oldc = col[u];
                            int b_old = bcnt[u * 7 + oldc];
                            for (int nc = 0; nc < 7; nc++) {
                                if (nc == oldc) continue;
                                int de = (int)bcnt[u * 7 + nc] - b_old;
                                if (tabu_col[u * 7 + nc] > step && E + de >= best_local_E) continue;
                                if (de < best_de) { best_de = de; best_type = 0; best_u = u; best_c = nc; tie_cnt = 1; }
                                else if (de == best_de && rng.rint(++tie_cnt) == 0) { best_type = 0; best_u = u; best_c = nc; }
                            }
                        }

                        // (B) Collect low-conflict out-vertices: scan all N5 with b <= 2 (super fast: ~15 microseconds!)
                        int min_b = 1e9;
                        cands.clear(); cand_b.clear();
                        for (int v = 0; v < N5; v++) {
                            if (col[v] >= 0) continue;
                            int base = v * 7;
                            int mb = bcnt[base];
                            for (int c = 1; c < 7; c++) if (bcnt[base + c] < mb) mb = bcnt[base + c];
                            if (mb < min_b) min_b = mb;
                        }
                        int thresh = min_b + 1;
                        for (int v = 0; v < N5; v++) {
                            if (col[v] >= 0) continue;
                            int base = v * 7;
                            for (int c = 0; c < 7; c++) {
                                int b = bcnt[base + c];
                                if (b <= thresh) {
                                    cands.push_back({v, c});
                                    cand_b.push_back(b);
                                }
                            }
                        }
                        // Also include ALL neighbors of in_conf with b <= thresh + 1 (local swaps!)
                        int ncands = (int)cands.size();
                        int stride = (ncands > 300) ? (ncands / 200) : 1;
                        int off = (stride > 1) ? rng.rint(stride) : 0;

                        for (int u : in_conf) {
                            int oldc = col[u];
                            int b_old = bcnt[u * 7 + oldc];
                            uint8_t cm_u = CMASK[oldc];
                            bool utabu = (tabu_rem[u] > step);
                            for (int ci = off; ci < ncands; ci += stride) {
                                int v = cands[ci].first;
                                int c = cands[ci].second;
                                int de = cand_b[ci] - b_old;
                                if (is_adj5(u, v) && (cm_u & (1 << c))) de--;
                                if ((utabu || tabu_add[v] > step) && E + de >= best_local_E) continue;
                                if (de < best_de) { best_de = de; best_type = 1; best_u = u; best_v = v; best_c = c; tie_cnt = 1; }
                                else if (de == best_de && rng.rint(++tie_cnt) == 0) { best_type = 1; best_u = u; best_v = v; best_c = c; }
                            }
                        }

                        if (best_type == -1) {
                            int u = in_conf[rng.rint((int)in_conf.size())];
                            int nc = (col[u] + 1 + rng.rint(6)) % 7;
                            rem_v(u, E); add_vc(u, nc, E);
                        } else if (best_type == 0) {
                            int oldc = col[best_u];
                            tabu_col[best_u * 7 + oldc] = step + 6 + rng.rint(12);
                            rem_v(best_u, E); add_vc(best_u, best_c, E);
                        } else {
                            int ten = 8 + rng.rint(16) + (int)in_conf.size() / 2;
                            tabu_add[best_u] = step + ten;
                            tabu_rem[best_v] = step + ten;
                            rem_v(best_u, E); add_vc(best_v, best_c, E);
                        }
                    }
                }
                total_steps.fetch_add(lsteps, memory_order_relaxed);
            });
        }
        for (auto& th : threads) th.join();

        auto el = chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now() - t0).count();
        int me = global_min_E.load();
        cout << "M=" << M << " min_E=" << me << " steps=" << total_steps.load() << " ms=" << el << endl << flush;
        if (me == 0) {
            cur_seed = best_col;
            cur_seed_cnt = M;
            // Save milestone witness!
            string wp = out_prefix + "_M" + to_string(M) + ".txt";
            ofstream fout(wp);
            for (int i = 0; i < N5; i++) {
                if (best_col[i] >= 0) {
                    for (int k = 0; k < 5; k++) fout << (int)coord5[i][k] << " ";
                    fout << (int)best_col[i] << "\n";
                }
            }
            if (M < 1085) M += 5;
            else if (M < 1095) M += 2;
            else M += 1;
        } else {
            // If we stepped by > 1 and failed, drop back to cur_seed_cnt + 1!
            if (M > cur_seed_cnt + 1) {
                M = cur_seed_cnt + 1;
            } else {
                cout << "Stalled at M=" << M << " (best certified pure-func d=6 = " << cur_seed_cnt << ")" << endl;
                break;
            }
        }
    }
    return 0;
}
"""


def main():
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    os.makedirs(tmp_dir, exist_ok=True)
    # Extract pure-func 1,050v seed from decoded_coset_d6_k1_M1092.txt along ax=2!
    pts = []
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d6_k1_M1092.txt") as f:
        for line in f:
            s = line.strip()
            if s:
                pts.append(tuple(map(int, s.split())))
    seen = set()
    seed_p = os.path.join(tmp_dir, "seed_func_d6_1050.txt")
    with open(seed_p, "w") as f:
        for p in pts:
            b = p[:2] + p[3:]
            c = p[2]
            if b not in seen:
                seen.add(b)
                f.write(f"{b[0]} {b[1]} {b[2]} {b[3]} {b[4]} {c}\n")

    cpp_p = os.path.join(tmp_dir, "d6_sf_func.cpp")
    bin_p = os.path.join(tmp_dir, "d6_sf_func")
    with open(cpp_p, "w") as f:
        f.write(CPP_D6_FUNC)
    env = os.environ.copy()
    env["TMPDIR"] = tmp_dir
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-pthread", cpp_p, "-o", bin_p], check=True, env=env)

    out_pref = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow6"
    print("=== Launching d=6 Pure Function-Graph Superfluid Tabu Ascent (1,050 -> 1,110) ===", flush=True)
    subprocess.run([bin_p, seed_p, out_pref, "8", "12000", "1060", "1110"], check=True)


if __name__ == "__main__":
    main()
