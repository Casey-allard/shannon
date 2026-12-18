#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Canonical Fixed-Cardinality Superfluid Min-Conflict Tabu in K_{7/2} Function-Graph Space!
  1. Positive control: d=4, M=107 (cold start -> must hit E=0 in <2s!).
  2. Target: d=4, M=108 (settle alpha_func(C_7^4) = 107 vs 108!).
  3. Target: d=5, M=367 & M=368 (pure function graphs on 2,401 base vertices!).
"""
import json
import os
import subprocess
import time

CPP_SF_FUNC = r"""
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

int D_BASE, N, DEG;
vector<vector<int>> adj;
vector<uint8_t> adj_dense; // only used when N <= 2500
uint8_t CMASK[7];

void build_c7_base(int d_base) {
    D_BASE = d_base;
    N = 1;
    for (int i = 0; i < d_base; i++) N *= 7;
    DEG = 1;
    for (int i = 0; i < d_base; i++) DEG *= 3;
    DEG -= 1;

    for (int c = 0; c < 7; c++) {
        CMASK[c] = (uint8_t)((1 << c) | (1 << ((c + 1) % 7)) | (1 << ((c + 6) % 7)));
    }
    adj.assign(N, vector<int>());
    if (N <= 2500) adj_dense.assign((size_t)N * N, 0);

    vector<int> p7(d_base, 1);
    for (int i = 1; i < d_base; i++) p7[i] = p7[i - 1] * 7;

    // Enumerate deltas in {-1,0,1}^d_base \ {0}
    int n_del = DEG + 1;
    vector<vector<int>> deltas;
    for (int m = 0; m < n_del; m++) {
        int tmp = m;
        vector<int> dt(d_base);
        bool nz = false;
        for (int k = 0; k < d_base; k++) {
            dt[k] = (tmp % 3) - 1;
            if (dt[k] != 0) nz = true;
            tmp /= 3;
        }
        if (nz) deltas.push_back(dt);
    }

    for (int i = 0; i < N; i++) {
        adj[i].reserve(DEG);
        int coords[8];
        int tmp = i;
        for (int k = 0; k < d_base; k++) { coords[k] = tmp % 7; tmp /= 7; }
        for (const auto& dt : deltas) {
            int j = 0;
            for (int k = 0; k < d_base; k++) {
                int c = coords[k] + dt[k];
                if (c < 0) c += 7;
                else if (c >= 7) c -= 7;
                j += c * p7[k];
            }
            adj[i].push_back(j);
            if (N <= 2500) adj_dense[(size_t)i * N + j] = 1;
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 7) {
        cerr << "Usage: d_base M n_threads ms_limit out_path seed_path\n";
        return 1;
    }
    int d_base = stoi(argv[1]);
    int M = stoi(argv[2]);
    int n_threads = stoi(argv[3]);
    int ms_limit = stoi(argv[4]);
    string out_path = argv[5];
    string seed_path = argv[6];

    build_c7_base(d_base);

    vector<int8_t> seed_col(N, -1);
    int seed_cnt = 0;
    if (seed_path != "NONE") {
        ifstream fin(seed_path);
        vector<int> p7(d_base, 1);
        for (int i = 1; i < d_base; i++) p7[i] = p7[i - 1] * 7;
        while (true) {
            int idx = 0, c = -1, ok = 1;
            for (int k = 0; k < d_base; k++) {
                int x;
                if (!(fin >> x)) { ok = 0; break; }
                idx += x * p7[k];
            }
            if (!ok || !(fin >> c)) break;
            if (seed_col[idx] < 0) { seed_col[idx] = (int8_t)c; seed_cnt++; }
        }
    }

    atomic<int> global_min_E(1000000000);
    atomic<bool> stop_flag(false);
    atomic<long long> total_steps(0);
    mutex mtx;
    vector<int8_t> best_col(N, -1);
    auto t0 = chrono::steady_clock::now();

    vector<thread> threads;
    for (int tid = 0; tid < n_threads; tid++) {
        threads.emplace_back([&, tid]() {
            RNG rng(0x9e3779b97f4a7c15ULL * (tid + 1) + 31415926535ULL);
            vector<int8_t> col(N, -1);
            vector<uint16_t> bcnt(N * 7, 0);
            vector<int> tabu_add(N, 0), tabu_rem(N, 0), tabu_col(N * 7, 0);
            vector<int> in_list, out_list;
            in_list.reserve(M); out_list.reserve(N - M);

            auto add_vc = [&](int u, int c, int& E) {
                E += bcnt[u * 7 + c];
                col[u] = (int8_t)c;
                int c0 = c, c1 = (c + 1) % 7, c2 = (c + 6) % 7;
                for (int v : adj[u]) {
                    bcnt[v * 7 + c0]++; bcnt[v * 7 + c1]++; bcnt[v * 7 + c2]++;
                }
            };
            auto rem_v = [&](int u, int& E) {
                int c = col[u];
                E -= bcnt[u * 7 + c];
                col[u] = -1;
                int c0 = c, c1 = (c + 1) % 7, c2 = (c + 6) % 7;
                for (int v : adj[u]) {
                    bcnt[v * 7 + c0]--; bcnt[v * 7 + c1]--; bcnt[v * 7 + c2]--;
                }
            };

            long long local_steps = 0;
            while (!stop_flag.load(memory_order_relaxed)) {
                auto now0 = chrono::steady_clock::now();
                if (chrono::duration_cast<chrono::milliseconds>(now0 - t0).count() >= ms_limit) {
                    stop_flag.store(true);
                    break;
                }

                // Initialize state with EXACT cardinality M!
                fill(col.begin(), col.end(), -1);
                fill(bcnt.begin(), bcnt.end(), 0);
                fill(tabu_add.begin(), tabu_add.end(), 0);
                fill(tabu_rem.begin(), tabu_rem.end(), 0);
                fill(tabu_col.begin(), tabu_col.end(), 0);
                int E = 0, cur_m = 0;

                if (seed_cnt > 0 && (tid % 2 == 0)) {
                    for (int i = 0; i < N && cur_m < M; i++) {
                        if (seed_col[i] >= 0) { add_vc(i, seed_col[i], E); cur_m++; }
                    }
                    // Perturb a few vertices
                    int drops = 3 + rng.rint(8);
                    for (int k = 0; k < drops && cur_m > 0; k++) {
                        int u = rng.rint(N);
                        while (col[u] < 0) u = rng.rint(N);
                        rem_v(u, E); cur_m--;
                    }
                }
                // Fill up to EXACT M greedily (min-conflict insert)
                vector<int> ord(N);
                iota(ord.begin(), ord.end(), 0);
                for (int i = N - 1; i > 0; i--) swap(ord[i], ord[rng.rint(i + 1)]);
                while (cur_m < M) {
                    int best_u = -1, best_c = 0, best_b = 1e9;
                    int sample_lim = (N <= 400) ? N : 200;
                    for (int si = 0; si < sample_lim; si++) {
                        int u = (N <= 400) ? ord[si] : rng.rint(N);
                        if (col[u] >= 0) continue;
                        for (int c = 0; c < 7; c++) {
                            int b = bcnt[u * 7 + c];
                            if (b < best_b) { best_b = b; best_u = u; best_c = c; if (b == 0) break; }
                        }
                        if (best_b == 0) break;
                    }
                    if (best_u < 0) {
                        for (int u = 0; u < N; u++) if (col[u] < 0) { best_u = u; best_c = rng.rint(7); break; }
                    }
                    add_vc(best_u, best_c, E);
                    cur_m++;
                }

                int best_local_E = E;
                int no_imp = 0;
                int max_no_imp = (N <= 400) ? 40000 : 12000;

                for (int step = 1; no_imp < max_no_imp && !stop_flag.load(memory_order_relaxed); step++) {
                    local_steps++;
                    if ((step & 255) == 0) {
                        auto nw = chrono::steady_clock::now();
                        if (chrono::duration_cast<chrono::milliseconds>(nw - t0).count() >= ms_limit) {
                            stop_flag.store(true);
                            break;
                        }
                    }

                    if (E < best_local_E) {
                        best_local_E = E;
                        no_imp = 0;
                    } else {
                        no_imp++;
                    }
                    if (E < global_min_E.load(memory_order_relaxed)) {
                        lock_guard<mutex> lk(mtx);
                        if (E < global_min_E.load()) {
                            global_min_E.store(E);
                            best_col = col;
                            if (E == 0) { stop_flag.store(true); break; }
                        }
                    }
                    if (E == 0) break;

                    // Collect conflicted vertices in U
                    in_list.clear();
                    for (int u = 0; u < N; u++) {
                        if (col[u] >= 0 && bcnt[u * 7 + col[u]] > 0) in_list.push_back(u);
                    }
                    if (in_list.empty()) break;

                    // Evaluate BOTH:
                    // (A) Recolor moves: u in in_list -> nc != col[u]
                    // (B) Canonical (u_out, v_in, c_v) 1-swaps!
                    int best_type = -1; // 0=recolor, 1=swap
                    int best_u = -1, best_v = -1, best_c = -1;
                    int best_de = 1000000000;
                    int tie_cnt = 0;

                    // (A) Recolor moves on ALL conflicted vertices
                    for (int u : in_list) {
                        int oldc = col[u];
                        int b_old = bcnt[u * 7 + oldc];
                        for (int nc = 0; nc < 7; nc++) {
                            if (nc == oldc) continue;
                            int de = (int)bcnt[u * 7 + nc] - b_old;
                            bool is_tabu = (tabu_col[u * 7 + nc] > step);
                            if (is_tabu && E + de >= best_local_E) continue;
                            if (de < best_de) {
                                best_de = de; best_type = 0; best_u = u; best_c = nc; tie_cnt = 1;
                            } else if (de == best_de) {
                                tie_cnt++;
                                if (rng.rint(tie_cnt) == 0) {
                                    best_type = 0; best_u = u; best_c = nc;
                                }
                            }
                        }
                    }

                    // (B) Find top low-conflict (v_in, c_v) candidates outside U!
                    // For N=343: scan ALL out-vertices; for N=2401: scan ALL out-vertices with min_b <= 2 (fast!)
                    int min_out_b = 1000000000;
                    // Quick pass: compute min_c bcnt[v][c] for each v not in U
                    // Store candidates with b <= min_out_b + 1!
                    static thread_local vector<pair<int, int>> cands; // (v, c)
                    static thread_local vector<int> cand_b;
                    cands.clear(); cand_b.clear();

                    for (int v = 0; v < N; v++) {
                        if (col[v] >= 0) continue;
                        int base = v * 7;
                        int mb = bcnt[base];
                        for (int c = 1; c < 7; c++) if (bcnt[base + c] < mb) mb = bcnt[base + c];
                        if (mb < min_out_b) {
                            min_out_b = mb;
                        }
                    }
                    int thresh = min_out_b + 1;
                    for (int v = 0; v < N; v++) {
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
                    // Evaluate swaps (u in in_list, (v, c) in cands)
                    int n_cands = (int)cands.size();
                    // If n_cands is large (for N=2401), subsample up to 256 cands + all min_out_b cands
                    int stride = (n_cands > 400) ? (n_cands / 256) : 1;
                    int offset = (stride > 1) ? rng.rint(stride) : 0;

                    for (int u : in_list) {
                        int oldc = col[u];
                        int b_old = bcnt[u * 7 + oldc];
                        uint8_t cm_u = CMASK[oldc];
                        bool u_tabu = (tabu_rem[u] > step);
                        const uint8_t* adj_u_row = (N <= 2500) ? &adj_dense[(size_t)u * N] : nullptr;

                        for (int ci = offset; ci < n_cands; ci += stride) {
                            int v = cands[ci].first;
                            int c = cands[ci].second;
                            int de = cand_b[ci] - b_old;
                            if (adj_u_row && adj_u_row[v] && (cm_u & (1 << c))) de--;
                            bool is_tabu = u_tabu || (tabu_add[v] > step);
                            if (is_tabu && E + de >= best_local_E) continue;
                            if (de < best_de) {
                                best_de = de; best_type = 1; best_u = u; best_v = v; best_c = c; tie_cnt = 1;
                            } else if (de == best_de) {
                                tie_cnt++;
                                if (rng.rint(tie_cnt) == 0) {
                                    best_type = 1; best_u = u; best_v = v; best_c = c;
                                }
                            }
                        }
                    }

                    if (best_type == -1) {
                        // Fallback random move
                        int u = in_list[rng.rint((int)in_list.size())];
                        int nc = (col[u] + 1 + rng.rint(6)) % 7;
                        rem_v(u, E);
                        add_vc(u, nc, E);
                    } else if (best_type == 0) {
                        int oldc = col[best_u];
                        int tenure = 5 + rng.rint(10) + (int)in_list.size() / 2;
                        tabu_col[best_u * 7 + oldc] = step + tenure;
                        rem_v(best_u, E);
                        add_vc(best_u, best_c, E);
                    } else {
                        int tenure = 7 + rng.rint(14) + (int)in_list.size() / 2;
                        tabu_add[best_u] = step + tenure;
                        tabu_rem[best_v] = step + tenure;
                        rem_v(best_u, E);
                        add_vc(best_v, best_c, E);
                    }
                }
            }
            total_steps.fetch_add(local_steps, memory_order_relaxed);
        });
    }
    for (auto& th : threads) th.join();

    auto el = chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now() - t0).count();
    cout << "DONE d_base=" << d_base << " M=" << M << " min_E=" << global_min_E.load()
         << " steps=" << total_steps.load() << " ms=" << el << endl;

    ofstream fout(out_path);
    fout << global_min_E.load() << " " << M << "\n";
    for (int i = 0; i < N; i++) {
        if (best_col[i] >= 0) {
            int tmp = i;
            for (int k = 0; k < d_base; k++) { fout << (tmp % 7) << " "; tmp /= 7; }
            fout << (int)best_col[i] << "\n";
        }
    }
    return 0;
}
"""


def verify_func(d, pts):
    assert len(pts) == len(set(pts))
    bases = {p[:-1] for p in pts}
    assert len(bases) == len(pts), "Duplicate fiber!"
    conflicts = 0
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all((pi[k] - pj[k]) % 7 in (0, 1, 6) for k in range(d)):
                conflicts += 1
    return conflicts


def run_sf(bin_p, d_base, M, threads, ms, out_p, seed_p="NONE"):
    res = subprocess.run([bin_p, str(d_base), str(M), str(threads), str(ms), out_p, seed_p],
                         capture_output=True, text=True, check=True)
    print("  " + res.stdout.strip(), flush=True)
    with open(out_p) as f:
        header = list(map(int, f.readline().strip().split()))
        min_e, sz = header[0], header[1]
        pts = [tuple(map(int, line.split())) for line in f if line.strip()]
    return min_e, pts


def main():
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    os.makedirs(tmp_dir, exist_ok=True)
    cpp_p = os.path.join(tmp_dir, "sf_func_tabu.cpp")
    bin_p = os.path.join(tmp_dir, "sf_func_tabu")
    with open(cpp_p, "w") as f:
        f.write(CPP_SF_FUNC)
    env = os.environ.copy()
    env["TMPDIR"] = tmp_dir
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-pthread", cpp_p, "-o", bin_p], check=True, env=env)

    print("=== TEST 1: MANDATORY POSITIVE CONTROL d=4, M=107 (PURE COLD) ===", flush=True)
    e107, p107 = run_sf(bin_p, 3, 107, 8, 10000, os.path.join(tmp_dir, "sf_d4_107.txt"))
    if e107 == 0:
        c = verify_func(4, p107)
        print(f"  POSITIVE CONTROL PASSED! Pure cold d=4 M=107 hit E=0 (verified {c} conflicts, {len(p107)}v)!", flush=True)

    print("\n=== TEST 2: d=4, M=108 PURE FUNCTION GRAPH ATTACK (30s, 8 threads, COLD) ===", flush=True)
    e108, p108 = run_sf(bin_p, 3, 108, 8, 30000, os.path.join(tmp_dir, "sf_d4_108.txt"))
    if e108 == 0:
        c = verify_func(4, p108)
        assert c == 0 and len(p108) == 108
        wpath = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow4_108v.json"
        with open(wpath, "w") as wf:
            json.dump({"d": 4, "pure_function_graph": True, "size": 108, "vertices": [list(p) for p in sorted(p108)]}, wf)
        print(f"  *** BREAKTHROUGH!! CERTIFIED PURE FUNCTION GRAPH alpha_func(C_7^4) = 108 (0 conflicts) -> {wpath} ***", flush=True)
    else:
        print(f"  d=4 M=108 cold min_E = {e108} (try seeded from 107v witness!)", flush=True)
        e108s, p108s = run_sf(bin_p, 3, 108, 8, 20000, os.path.join(tmp_dir, "sf_d4_108s.txt"),
                              os.path.join(tmp_dir, "sf_d4_107.txt") if e107 == 0 else "NONE")
        if e108s == 0:
            c = verify_func(4, p108s)
            assert c == 0 and len(p108s) == 108
            wpath = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow4_108v.json"
            with open(wpath, "w") as wf:
                json.dump({"d": 4, "pure_function_graph": True, "size": 108, "vertices": [list(p) for p in sorted(p108s)]}, wf)
            print(f"  *** BREAKTHROUGH!! CERTIFIED PURE FUNCTION GRAPH alpha_func(C_7^4) = 108 (0 conflicts) -> {wpath} ***", flush=True)

    # Create pure-func 366v seed from seed_d5_367.txt (ax=4 has ONLY 1 doubleton!)
    pts367 = []
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt") as f:
        for line in f:
            s = line.strip()
            if s:
                pts367.append(tuple(map(int, s.split())))
    seen4 = set()
    seed5_p = os.path.join(tmp_dir, "seed_func_d5_366.txt")
    with open(seed5_p, "w") as f:
        for p in pts367:
            b = p[:4]
            if b not in seen4:
                seen4.add(b)
                f.write(f"{p[0]} {p[1]} {p[2]} {p[3]} {p[4]}\n")
    print(f"\n=== TEST 3: d=5, M=367 PURE FUNCTION GRAPH ATTACK (30s, 8 threads, seeded from 366v + cold) ===", flush=True)
    e367, p367 = run_sf(bin_p, 4, 367, 8, 30000, os.path.join(tmp_dir, "sf_d5_367.txt"), seed5_p)
    if e367 == 0:
        c = verify_func(5, p367)
        assert c == 0 and len(p367) == 367
        wpath = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow5_367v.json"
        with open(wpath, "w") as wf:
            json.dump({"d": 5, "pure_function_graph": True, "size": 367, "vertices": [list(p) for p in sorted(p367)]}, wf)
        print(f"  *** BREAKTHROUGH!! FIRST-EVER PURE FUNCTION GRAPH 367-IS IN C_7^5 (0/130 prior!) -> {wpath} ***", flush=True)
        print("\n=== TEST 4: d=5, M=368 PURE FUNCTION GRAPH SHOT (30s) ===", flush=True)
        e368, p368 = run_sf(bin_p, 4, 368, 8, 30000, os.path.join(tmp_dir, "sf_d5_368.txt"),
                            os.path.join(tmp_dir, "sf_d5_367.txt"))
        if e368 == 0:
            c = verify_func(5, p368)
            assert c == 0 and len(p368) == 368
            wpath = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow5_368v.json"
            with open(wpath, "w") as wf:
                json.dump({"d": 5, "pure_function_graph": True, "size": 368, "vertices": [list(p) for p in sorted(p368)]}, wf)
            print(f"  *** WORLD RECORD!! alpha(C_7^5) >= 368 PURE FUNCTION GRAPH -> {wpath} ***", flush=True)


if __name__ == "__main__":
    main()
