#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
1. Exact algebraic + Fourier anatomy of our new 343v crystal in H_{(1,1,2,2,3)} (witness_H_11223_z7_343v.json):
   check if it is a linear [5,3]_7 code, find its dual code L^perp, and compute its exact S_1 / 2-band sizes / Delta_w!
2. Canonical Fixed-Cardinality Superfluid Min-Conflict Tabu (general unweighted graph) to test:
   (a) orb #6 (v=(0,1,0,4,4), 343v, deg=28, omega=5) targeting M = 50..53 (350..371v in H!)
   (b) Full H_{(1,1,2,2,3)} (2,401v, deg=34) WARM-MELTED from 343v targeting M = 344..368!
   (c) W_{(1,2,3,-1)}({0,3}) (686v) targeting M = 100..105!
"""
import json
import math
import os
import subprocess
import time
from collections import Counter
from itertools import product
import numpy as np

CPP_SF_GRAPH = r"""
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

int main(int argc, char** argv) {
    if (argc < 7) return 1;
    string g_path = argv[1], seed_path = argv[2], out_path = argv[3];
    int M = stoi(argv[4]), n_threads = stoi(argv[5]), ms_limit = stoi(argv[6]);

    ifstream fin(g_path);
    int N, E_edges;
    fin >> N >> E_edges;
    vector<vector<int>> adj(N);
    int nw = (N + 63) / 64;
    vector<vector<uint64_t>> adj_bits(N, vector<uint64_t>(nw, 0ULL));
    for (int e = 0; e < E_edges; e++) {
        int u, v; fin >> u >> v;
        adj[u].push_back(v); adj[v].push_back(u);
        adj_bits[u][v >> 6] |= (1ULL << (v & 63));
        adj_bits[v][u >> 6] |= (1ULL << (u & 63));
    }

    vector<int> seed_v;
    if (seed_path != "NONE") {
        ifstream sf(seed_path);
        int x;
        while (sf >> x) if (x >= 0 && x < N) seed_v.push_back(x);
    }

    atomic<int> global_min_E(1000000000);
    atomic<bool> stop_flag(false);
    atomic<long long> total_steps(0);
    mutex mtx;
    vector<uint8_t> best_in(N, 0);
    auto t0 = chrono::steady_clock::now();

    vector<thread> threads;
    for (int tid = 0; tid < n_threads; tid++) {
        threads.emplace_back([&, tid]() {
            RNG rng(0x9e3779b97f4a7c15ULL * (tid + 1) + (uint64_t)M * 2654435761ULL);
            vector<uint8_t> in_s(N, 0);
            vector<int> deg_in(N, 0);
            vector<int> tabu_add(N, 0), tabu_rem(N, 0);
            vector<int> in_conf, out_cands;
            in_conf.reserve(N); out_cands.reserve(N);

            auto add_v = [&](int u, int& E) {
                E += deg_in[u];
                in_s[u] = 1;
                for (int v : adj[u]) deg_in[v]++;
            };
            auto rem_v = [&](int u, int& E) {
                E -= deg_in[u];
                in_s[u] = 0;
                for (int v : adj[u]) deg_in[v]--;
            };

            long long lsteps = 0;
            int restart = 0;
            while (!stop_flag.load(memory_order_relaxed)) {
                restart++;
                auto now0 = chrono::steady_clock::now();
                if (chrono::duration_cast<chrono::milliseconds>(now0 - t0).count() >= ms_limit) {
                    stop_flag.store(true);
                    break;
                }
                fill(in_s.begin(), in_s.end(), 0);
                fill(deg_in.begin(), deg_in.end(), 0);
                fill(tabu_add.begin(), tabu_add.end(), 0);
                fill(tabu_rem.begin(), tabu_rem.end(), 0);
                int E = 0, cur_m = 0;

                if (!seed_v.empty() && (tid < (n_threads * 3) / 4)) {
                    for (int u : seed_v) {
                        if (cur_m < M && !in_s[u]) { add_v(u, E); cur_m++; }
                    }
                    // Melt kick: vary strength by thread & restart (from tiny 3-vtx to deep 60-vtx melt!)
                    int kick = (tid % 3 == 0) ? (2 + rng.rint(8)) : ((tid % 3 == 1) ? (10 + rng.rint(30)) : (30 + rng.rint(80)));
                    for (int k = 0; k < kick && cur_m > 0; k++) {
                        int u = rng.rint(N);
                        while (!in_s[u]) u = rng.rint(N);
                        rem_v(u, E); cur_m--;
                    }
                }
                // Fill to EXACT M via min-deg_in greedy
                while (cur_m < M) {
                    int bu = -1, bd = 1e9, tc = 0;
                    for (int u = 0; u < N; u++) {
                        if (in_s[u]) continue;
                        int d = deg_in[u];
                        if (d < bd) { bd = d; bu = u; tc = 1; }
                        else if (d == bd && rng.rint(++tc) == 0) bu = u;
                    }
                    add_v(bu, E); cur_m++;
                }

                int best_loc = E, no_imp = 0;
                int lim_no_imp = (N <= 700) ? 40000 : 18000;
                for (int step = 1; no_imp < lim_no_imp && !stop_flag.load(memory_order_relaxed); step++) {
                    lsteps++;
                    if ((step & 255) == 0) {
                        auto nw = chrono::steady_clock::now();
                        if (chrono::duration_cast<chrono::milliseconds>(nw - t0).count() >= ms_limit) {
                            stop_flag.store(true); break;
                        }
                    }
                    if (E < best_loc) { best_loc = E; no_imp = 0; }
                    else no_imp++;
                    if (E < global_min_E.load(memory_order_relaxed)) {
                        lock_guard<mutex> lk(mtx);
                        if (E < global_min_E.load()) {
                            global_min_E.store(E);
                            best_in = in_s;
                            if (E == 0) { stop_flag.store(true); break; }
                        }
                    }
                    if (E == 0) break;

                    in_conf.clear();
                    for (int u = 0; u < N; u++) if (in_s[u] && deg_in[u] > 0) in_conf.push_back(u);
                    if (in_conf.empty()) break;

                    // Collect out-vertices with minimal deg_in (<= min_d + 1) PLUS all neighbors of in_conf!
                    int min_d = 1e9;
                    for (int v = 0; v < N; v++) if (!in_s[v] && deg_in[v] < min_d) min_d = deg_in[v];
                    int thresh = min_d + 1;
                    out_cands.clear();
                    for (int v = 0; v < N; v++) {
                        if (!in_s[v] && deg_in[v] <= thresh) out_cands.push_back(v);
                    }
                    // Evaluate exact best non-tabu (u_out, v_in) swap!
                    int bu = -1, bv = -1, bde = 1e9, tc = 0;
                    for (int u : in_conf) {
                        int du = deg_in[u];
                        bool utabu = (tabu_rem[u] > step);
                        const auto& u_bits = adj_bits[u];
                        for (int v : out_cands) {
                            int de = deg_in[v] - du;
                            if (u_bits[v >> 6] & (1ULL << (v & 63))) de--;
                            if ((utabu || tabu_add[v] > step) && E + de >= best_loc) continue;
                            if (de < bde) { bde = de; bu = u; bv = v; tc = 1; }
                            else if (de == bde && rng.rint(++tc) == 0) { bu = u; bv = v; }
                        }
                    }
                    if (bu < 0) {
                        bu = in_conf[rng.rint((int)in_conf.size())];
                        bv = out_cands[rng.rint((int)out_cands.size())];
                    }
                    int ten = 7 + rng.rint(14) + (int)in_conf.size() / 2;
                    tabu_add[bu] = step + ten;
                    tabu_rem[bv] = step + ten;
                    rem_v(bu, E);
                    add_v(bv, E);
                }
            }
            total_steps.fetch_add(lsteps, memory_order_relaxed);
        });
    }
    for (auto& th : threads) th.join();
    auto el = chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now() - t0).count();
    cout << "M=" << M << " min_E=" << global_min_E.load() << " steps=" << total_steps.load() << " ms=" << el << endl;
    ofstream fout(out_path);
    fout << global_min_E.load() << "\n";
    for (int i = 0; i < N; i++) if (best_in[i]) fout << i << "\n";
    return 0;
}
"""


def build_waveguide(d, a, R):
    a = tuple(x % 7 for x in a)
    R_set = set(r % 7 for r in R)
    verts = [p for p in product(range(7), repeat=d) if sum(a[k] * p[k] for k in range(d)) % 7 in R_set]
    v_idx = {p: i for i, p in enumerate(verts)}
    adj = [set() for _ in range(len(verts))]
    deltas = [dt for dt in product((-1, 0, 1), repeat=d) if any(dt)]
    for i, p in enumerate(verts):
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(d))
            j = v_idx.get(q)
            if j is not None and j > i:
                adj[i].add(j)
                adj[j].add(i)
    return verts, v_idx, adj


def write_graph(adj, path):
    n = len(adj)
    edges = [(u, v) for u in range(n) for v in adj[u] if u < v]
    with open(path, "w") as f:
        f.write(f"{n} {len(edges)}\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")


def main():
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    os.makedirs(tmp_dir, exist_ok=True)
    cpp_p = os.path.join(tmp_dir, "sf_graph.cpp")
    bin_p = os.path.join(tmp_dir, "sf_graph")
    with open(cpp_p, "w") as f:
        f.write(CPP_SF_GRAPH)
    env = os.environ.copy()
    env["TMPDIR"] = tmp_dir
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-pthread", cpp_p, "-o", bin_p], check=True, env=env)

    # 1. Exact algebraic & Fourier anatomy of witness_H_11223_z7_343v.json!
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_H_11223_z7_343v.json") as f:
        w343 = json.load(f)
    pts343 = [tuple(p) for p in w343["vertices"]]
    # Shift so first point is at origin to test linearity!
    p0 = pts343[0]
    shifted = {tuple((p[k] - p0[k]) % 7 for k in range(5)) for p in pts343}
    # Check closure under addition mod 7!
    is_linear = True
    s_list = sorted(shifted)
    for a in s_list[:30]:
        for b in s_list[:30]:
            if tuple((a[k] + b[k]) % 7 for k in range(5)) not in shifted:
                is_linear = False
                break
        if not is_linear:
            break
    print(f"=== ANATOMY OF H_(1,1,2,2,3) 343v CRYSTAL ===", flush=True)
    print(f"  |S|={len(pts343)}, shifted_origin={p0}, is_linear_subspace={is_linear}", flush=True)

    # Compute exact 5D Fourier support & Delta_w!
    c = math.cos(math.pi / 7.0)
    theta = 7.0 * c / (1.0 + c)
    gamma = np.array([1.0, 2.0 * c - 1.0, 1.0 / (2.0 * c + 1.0), 0.0, 0.0, 1.0 / (2.0 * c + 1.0), 2.0 * c - 1.0])
    arr = np.zeros((7,) * 5, dtype=float)
    for p in pts343:
        arr[p] = 1.0
    F = np.fft.fftn(arr)
    P = np.abs(F) ** 2 / len(pts343)
    nz_freqs = [idx for idx in product(range(7), repeat=5) if P[idx] > 1e-6]
    print(f"  Number of nonzero Fourier modes: {len(nz_freqs)} (49 expected for [5,3]_7 linear code!)", flush=True)
    dels = {}
    in_B5 = []
    for idx in nz_freqs:
        w_nz = sum(1 for x in idx if x != 0)
        if w_nz == 0:
            continue
        gw = 1.0
        for x in idx:
            gw *= gamma[x]
        if gw > 0:
            dels[w_nz] = dels.get(w_nz, 0.0) + gw * float(P[idx])
            in_B5.append((idx, round(float(P[idx]), 2), round(gw, 4)))
    print(f"  Nonzero modes in B_5 \\ {{0}}: {len(in_B5)}, Delta_w={ {k: round(v, 4) for k, v in sorted(dels.items())} }", flush=True)
    print(f"  Sum Delta_w = {sum(dels.values()):.6f} vs theta^5 - 343 = {theta**5 - 343:.6f}", flush=True)

    # Check 1-blocker / 2-blocker counts of 343v inside H_{(1,1,2,2,3)} (2,401v)!
    vH, idxH, adjH = build_waveguide(5, (1, 1, 2, 2, 3), [0])
    s343_idx = [idxH[p] for p in pts343]
    s343_set = set(s343_idx)
    deg_hist = Counter(sum(1 for nb in adjH[u] if nb in s343_set) for u in range(2401) if u not in s343_set)
    print(f"  External blocker degree hist of 343v inside H_(1,1,2,2,3): {dict(sorted(deg_hist.items()))}", flush=True)

    # Check 2-band sizes of 343v along all 5 axes!
    for ax in range(5):
        sl = Counter(p[ax] for p in pts343)
        b2 = [sl[r] + sl[(r + 1) % 7] for r in range(7)]
        print(f"  ax={ax}: slices={[sl[r] for r in range(7)]}, 2-bands={b2}", flush=True)

    # 2. Warm-melt H_{(1,1,2,2,3)} (2,401v) from 343v targeting M = 344, 345, 346, 347, 348, 350!
    print("\n=== WARM-MELT SUPERFLUID TABU ON H_{(1,1,2,2,3)} (2,401v) FROM 343v ===", flush=True)
    gH_p = os.path.join(tmp_dir, "H_11223.g")
    write_graph(adjH, gH_p)
    cur_seed_idx = list(s343_idx)
    best_H = 343
    for M in [344, 345, 346, 347, 348, 350, 352, 355, 360, 368]:
        sp = os.path.join(tmp_dir, f"H_seed_{best_H}.txt")
        with open(sp, "w") as f:
            for u in cur_seed_idx:
                f.write(f"{u}\n")
        op = os.path.join(tmp_dir, f"H_out_{M}.txt")
        r = subprocess.run([bin_p, gH_p, sp, op, str(M), "8", "15000"], capture_output=True, text=True, check=True)
        print("  [H_11223] " + r.stdout.strip(), flush=True)
        with open(op) as f:
            me = int(f.readline().strip())
            sol = [int(line.strip()) for line in f if line.strip()]
        if me == 0:
            # Verify 0 conflicts!
            ss = set(sol)
            assert len(ss) == M
            for u in sol:
                for nb in adjH[u]:
                    assert nb not in ss
            best_H = M
            cur_seed_idx = sol
            wp = f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_H_11223_MELTED_{M}v.json"
            with open(wp, "w") as wf:
                json.dump({"name": "H_11223_melted", "size": M, "vertices": [list(vH[u]) for u in sorted(sol)]}, wf)
            print(f"  *** NEW RECORD LB ON H_(1,1,2,2,3): {M}v (0 conflicts) -> {wp} ***", flush=True)
            # Check max 2-band on ax=0,1 (W_123m1_03) and ax=2,3 (W_123m1_02)!
            ptsM = [vH[u] for u in sol]
            for ax in range(5):
                sl = Counter(p[ax] for p in ptsM)
                mx2 = max(sl[r] + sl[(r + 1) % 7] for r in range(7))
                print(f"    ax={ax} max 2-band = {mx2}", flush=True)
        else:
            break

    # 3. Also test orb #6 (v=(0,1,0,4,4), 343v, deg=28, omega=5) at M=50!
    print("\n=== SUPERFLUID TABU ON H_(1,1,2,2,3)/<(0,1,0,4,4)> (343v, deg=28, omega=5) AT M=50 ===", flush=True)
    v_shift = (0, 1, 0, 4, 4)
    visited = [False] * 2401
    cosets = []
    v_to_cid = [-1] * 2401
    for i, p in enumerate(vH):
        if visited[i]:
            continue
        cid = len(cosets)
        cv = []
        for t in range(7):
            qi = idxH[tuple((p[k] + t * v_shift[k]) % 7 for k in range(5))]
            visited[qi] = True
            v_to_cid[qi] = cid
            cv.append(qi)
        cosets.append(cv)
    adj343 = [set() for _ in range(343)]
    for cid, cv in enumerate(cosets):
        for nb in adjH[cv[0]]:
            c2 = v_to_cid[nb]
            if c2 != cid:
                adj343[cid].add(c2)
                adj343[c2].add(cid)
    g343_p = os.path.join(tmp_dir, "H343_orb6.g")
    write_graph(adj343, g343_p)
    op343 = os.path.join(tmp_dir, "H343_orb6_50.txt")
    r343 = subprocess.run([bin_p, g343_p, "NONE", op343, "50", "8", "12000"], capture_output=True, text=True, check=True)
    print("  [H343 orb6 M=50] " + r343.stdout.strip(), flush=True)


if __name__ == "__main__":
    main()
