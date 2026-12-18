#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Upgraded d=6 Pure Function-Graph Superfluid Tabu (ZERO subsampling of conflicted-vertex neighbors!):
  1. Non-product pure function-graph ascent from our certified 1,085v (witness_func_c7_pow6_M1085.txt)!
  2. Pure function-graph ascent from seed_d6_1109.txt projected along ax=0 (1,097v -> 1,098..1,110)!
"""
import json
import os
import subprocess
import time
from collections import Counter

CPP_D6_FUNC_V2 = r"""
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
    int deltas[DEG5][5], dc = 0;
    for (int m = 0; m < 243; m++) {
        int tmp = m, dt[5]; bool nz = false;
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
    init_c7_5();
    string seed_path = argv[1];
    string out_prefix = argv[2];
    int n_threads = stoi(argv[3]);
    int ms_per_M = stoi(argv[4]);
    int target_M = stoi(argv[5]);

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
    cout << "Loaded d=6 seed: " << cur_seed_cnt << " vertices." << endl;

    int M = cur_seed_cnt + 1;
    while (M <= target_M) {
        auto t0 = chrono::steady_clock::now();
        atomic<int> global_min_E(1000000000);
        atomic<bool> stop_flag(false);
        atomic<long long> total_steps(0);
        mutex mtx;
        vector<int8_t> best_col(N5, -1);

        vector<thread> threads;
        for (int tid = 0; tid < n_threads; tid++) {
            threads.emplace_back([&, tid]() {
                RNG rng(0x517cc1b727220a95ULL * (tid + 1) + (uint64_t)M * 998244353ULL);
                vector<int8_t> col(N5, -1);
                vector<uint16_t> bcnt(N5 * 7, 0);
                vector<int> tabu_add(N5, 0), tabu_rem(N5, 0), tabu_col(N5 * 7, 0);
                vector<uint32_t> mark(N5, 0);
                uint32_t cur_mark = 1;
                vector<int> in_conf;
                vector<pair<int, int>> cands;
                vector<int> cand_b;
                in_conf.reserve(1024); cands.reserve(8192); cand_b.reserve(8192);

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
                    if (chrono::duration_cast<chrono::milliseconds>(now0 - t0).count() >= ms_per_M) {
                        stop_flag.store(true); break;
                    }
                    fill(col.begin(), col.end(), -1);
                    fill(bcnt.begin(), bcnt.end(), 0);
                    fill(tabu_add.begin(), tabu_add.end(), 0);
                    fill(tabu_rem.begin(), tabu_rem.end(), 0);
                    fill(tabu_col.begin(), tabu_col.end(), 0);
                    int E = 0, cur_m = 0;
                    for (int i = 0; i < N5 && cur_m < M; i++) {
                        if (cur_seed[i] >= 0) { add_vc(i, cur_seed[i], E); cur_m++; }
                    }
                    if (tid % 2 == 1) {
                        int nd = 1 + rng.rint(12);
                        for (int k = 0; k < nd && cur_m > 0; k++) {
                            int u = rng.rint(N5);
                            while (col[u] < 0) u = rng.rint(N5);
                            rem_v(u, E); cur_m--;
                        }
                    }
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

                    int best_loc = E, no_imp = 0;
                    for (int step = 1; no_imp < 12000 && !stop_flag.load(memory_order_relaxed); step++) {
                        lsteps++;
                        if ((step & 63) == 0) {
                            auto nw = chrono::steady_clock::now();
                            if (chrono::duration_cast<chrono::milliseconds>(nw - t0).count() >= ms_per_M) {
                                stop_flag.store(true); break;
                            }
                        }
                        if (E < best_loc) { best_loc = E; no_imp = 0; }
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
                        for (int u = 0; u < N5; u++) if (col[u] >= 0 && bcnt[u * 7 + col[u]] > 0) in_conf.push_back(u);
                        if (in_conf.empty()) break;

                        int best_type = -1, best_u = -1, best_v = -1, best_c = -1, best_de = 1e9, tc = 0;

                        // (A) Recolor moves on conflicted vertices AND their colored neighbors (1-hop Kempe!)
                        for (int u : in_conf) {
                            int oldc = col[u], b_old = bcnt[u * 7 + oldc];
                            for (int nc = 0; nc < 7; nc++) {
                                if (nc == oldc) continue;
                                int de = (int)bcnt[u * 7 + nc] - b_old;
                                if (tabu_col[u * 7 + nc] > step && E + de >= best_loc) continue;
                                if (de < best_de) { best_de = de; best_type = 0; best_u = u; best_c = nc; tc = 1; }
                                else if (de == best_de && rng.rint(++tc) == 0) { best_type = 0; best_u = u; best_c = nc; }
                            }
                        }

                        // (B1) EXACT local swap: EVERY non-U neighbor v of EVERY conflicted u in in_conf with b <= 2 (ZERO subsampling!)
                        cur_mark++;
                        if (cur_mark == 0) { fill(mark.begin(), mark.end(), 0); cur_mark = 1; }
                        for (int u : in_conf) {
                            int oldc = col[u], b_old = bcnt[u * 7 + oldc];
                            uint8_t cm_u = CMASK[oldc];
                            bool utabu = (tabu_rem[u] > step);
                            for (int k = 0; k < DEG5; k++) {
                                int v = adj5[u][k];
                                if (col[v] >= 0) continue;
                                mark[v] = cur_mark;
                                int base = v * 7;
                                for (int c = 0; c < 7; c++) {
                                    int b = bcnt[base + c];
                                    if (b > 2) continue;
                                    int de = b - b_old - ((cm_u & (1 << c)) ? 1 : 0);
                                    if ((utabu || tabu_add[v] > step) && E + de >= best_loc) continue;
                                    if (de < best_de) { best_de = de; best_type = 1; best_u = u; best_v = v; best_c = c; tc = 1; }
                                    else if (de == best_de && rng.rint(++tc) == 0) { best_type = 1; best_u = u; best_v = v; best_c = c; }
                                }
                            }
                        }

                        // (B2) Global min-conflict out-vertices (b <= 1) across ALL 16,807 base vertices!
                        cands.clear(); cand_b.clear();
                        int min_b = 1e9;
                        for (int v = 0; v < N5; v++) {
                            if (col[v] >= 0) continue;
                            int base = v * 7;
                            int mb = bcnt[base];
                            for (int c = 1; c < 7; c++) if (bcnt[base + c] < mb) mb = bcnt[base + c];
                            if (mb < min_b) min_b = mb;
                        }
                        int thresh = min_b;
                        for (int v = 0; v < N5; v++) {
                            if (col[v] >= 0 || mark[v] == cur_mark) continue;
                            int base = v * 7;
                            for (int c = 0; c < 7; c++) {
                                int b = bcnt[base + c];
                                if (b <= thresh) { cands.push_back({v, c}); cand_b.push_back(b); }
                            }
                        }
                        int ncands = (int)cands.size();
                        int stride = (ncands > 256) ? (ncands / 128) : 1;
                        int off = (stride > 1) ? rng.rint(stride) : 0;
                        for (int u : in_conf) {
                            int oldc = col[u], b_old = bcnt[u * 7 + oldc];
                            bool utabu = (tabu_rem[u] > step);
                            for (int ci = off; ci < ncands; ci += stride) {
                                int v = cands[ci].first, c = cands[ci].second;
                                int de = cand_b[ci] - b_old; // not adjacent since mark[v] != cur_mark!
                                if ((utabu || tabu_add[v] > step) && E + de >= best_loc) continue;
                                if (de < best_de) { best_de = de; best_type = 1; best_u = u; best_v = v; best_c = c; tc = 1; }
                                else if (de == best_de && rng.rint(++tc) == 0) { best_type = 1; best_u = u; best_v = v; best_c = c; }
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
            string wp = out_prefix + "_M" + to_string(M) + ".txt";
            ofstream fout(wp);
            for (int i = 0; i < N5; i++) {
                if (best_col[i] >= 0) {
                    for (int k = 0; k < 5; k++) fout << (int)coord5[i][k] << " ";
                    fout << (int)best_col[i] << "\n";
                }
            }
            M += 1;
        } else {
            cout << "Stalled at M=" << M << " (best certified = " << cur_seed_cnt << ")" << endl;
            break;
        }
    }
    return 0;
}
"""


def main():
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    os.makedirs(tmp_dir, exist_ok=True)
    cpp_p = os.path.join(tmp_dir, "d6_sf_func_v2.cpp")
    bin_p = os.path.join(tmp_dir, "d6_sf_func_v2")
    with open(cpp_p, "w") as f:
        f.write(CPP_D6_FUNC_V2)
    env = os.environ.copy()
    env["TMPDIR"] = tmp_dir
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-pthread", cpp_p, "-o", bin_p], check=True, env=env)

    # Track 1: Push non-product pure function graph from 1,085!
    print("=== TRACK 1: Non-Product Pure Function-Graph Push (from 1,085v) ===", flush=True)
    subprocess.run([bin_p, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow6_M1085.txt",
                    "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_d6_nonprod", "8", "18000", "1110"], check=True)

    # Track 2: Extract 1,097v pure function graph from seed_d6_1109.txt along ax=0 and push -> 1,110!
    pts1109 = []
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt") as f:
        for line in f:
            if line.strip():
                pts1109.append(tuple(map(int, line.split())))
    seen = set()
    s1097_p = os.path.join(tmp_dir, "seed_func_d6_1097.txt")
    with open(s1097_p, "w") as f:
        for p in pts1109:
            b = p[1:]  # drop ax=0 as color!
            c = p[0]
            if b not in seen:
                seen.add(b)
                f.write(f"{b[0]} {b[1]} {b[2]} {b[3]} {b[4]} {c}\n")
    print(f"\n=== TRACK 2: Pure Function-Graph Push from seed_d6_1109 ax=0 ({len(seen)}v -> 1,110) ===", flush=True)
    subprocess.run([bin_p, s1097_p,
                    "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_d6_from1109", "8", "18000", "1110"], check=True)


if __name__ == "__main__":
    main()
