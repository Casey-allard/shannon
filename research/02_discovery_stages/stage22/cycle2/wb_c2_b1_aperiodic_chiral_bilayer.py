#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B (Strike B1-Chiral):
Aperiodic Chiral (Fibonacci / Sturmian) (1,1,-3)/(1,3,-1) Bilayer Waveguide Switching at d = 6, 7, 8!
Tests whether breaking periodic Bragg stacking via golden-ratio Sturmian words (LRLLRLR on Z_7)
switching between conjugate chiral 3D waveguide orientations L=(1,3,-1) and R=(1,1,-3) / (1,-3,1)
lifts independent-set density & packing LP beyond periodic bilayer stacking!

Also tests exact chiral interpenetration blowups on C_7^6 = C_7^3 ⊠ C_7^3, C_7^7 = C_7^5 ⊠ C_7^2, and C_7^8 = C_7^4 ⊠ C_7^4!
"""
import json
import os
import subprocess
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


def build_c7_3_crystals():
    """Find left-handed L and right-handed R optimal 33-ISs in C_7^3 locked to (1,3,-1) and (1,1,-3)."""
    V3 = list(product(range(7), repeat=3))
    v3i = {p: i for i, p in enumerate(V3)}
    box3 = list(product((0, 1), repeat=3))

    def solve_in_wg(normal, keep):
        sub = [p for p in V3 if sum(normal[k]*p[k] for k in range(3)) % 7 in keep]
        si = {p: i for i, p in enumerate(sub)}
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(len(sub))]
        seen = set()
        for p in V3:
            cl = tuple(sorted(si[q] for b in box3 for q in [tuple((p[k]+b[k])%7 for k in range(3))] if q in si))
            if len(cl) >= 2 and cl not in seen:
                seen.add(cl)
                m.AddAtMostOne(x[i] for i in cl)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 4
        s.parameters.max_time_in_seconds = 10.0
        st = s.Solve(m)
        pts = [sub[i] for i in range(len(sub)) if s.Value(x[i])]
        return pts

    L_33 = solve_in_wg((1, 3, 6), {0, 1, 2, 3, 4})
    R_33 = solve_in_wg((1, 1, 4), {0, 1, 2, 3, 4})
    return L_33, R_33


def test_sturmian_bilayer_d6(tmp_dir):
    """Compare Periodic (LLLLLLL) vs Alternating (LRLRLRL) vs Sturmian/Fibonacci (LRLLRLR) chiral
       3+3 bilayer waveguides on C_7^6 = C_7^3 ⊠ C_7^3!
       For each x in W_base (3D sheared box circ(1,3,6), 125v, alpha=33!), let t = (x_0 + 3 x_1 + 6 x_2) mod 7 in {0..4}
       (or t = (x_0 + x_1 + x_2) mod 7 in {0..6} — full 7-cycle phase!).
       On slice t, y in C_7^3 is restricted to:
         - Mode L: circ(1, 3, 6) + phase_t  (125v!)
         - Mode R: circ(1, 6, 3) + phase_t  (125v, chiral mirror!)
       Total graph size = 125 * 125 = 15,625v (same 5^6 volume as W_5^6, but APERIODICALLY SWITCHED!)!
       Measure exact |E|, avg_deg, and cold/seeded Superfluid Tabu independent set size!"""
    # Build C++ superfluid graph solver if not yet built in tmp_dir
    sf_bin = os.path.join(tmp_dir, "sf_graph_c2")
    if not os.path.isfile(sf_bin):
        cpp_src = r"""
#include <bits/stdc++.h>
using namespace std;
struct RNG {
    uint64_t s;
    RNG(uint64_t seed) : s(seed) {}
    inline uint64_t next() { uint64_t x = s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; return s = x; }
    inline int rint(int n) { return (int)(next() % (uint64_t)n); }
};
int main(int argc, char** argv) {
    string g_path = argv[1], out_path = argv[2];
    int M = stoi(argv[3]), n_threads = stoi(argv[4]), ms_limit = stoi(argv[5]);
    ifstream fin(g_path);
    int N, E_edges; fin >> N >> E_edges;
    vector<vector<int>> adj(N);
    int nw = (N + 63) / 64;
    vector<vector<uint64_t>> adj_bits(N, vector<uint64_t>(nw, 0ULL));
    for (int e = 0; e < E_edges; e++) {
        int u, v; fin >> u >> v;
        adj[u].push_back(v); adj[v].push_back(u);
        adj_bits[u][v >> 6] |= (1ULL << (v & 63));
        adj_bits[v][u >> 6] |= (1ULL << (u & 63));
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
            vector<int> deg_in(N, 0), tabu_add(N, 0), tabu_rem(N, 0), in_conf, out_cands;
            in_conf.reserve(N); out_cands.reserve(N);
            auto add_v = [&](int u, int& E) { E += deg_in[u]; in_s[u] = 1; for (int v : adj[u]) deg_in[v]++; };
            auto rem_v = [&](int u, int& E) { E -= deg_in[u]; in_s[u] = 0; for (int v : adj[u]) deg_in[v]--; };
            long long lsteps = 0;
            while (!stop_flag.load(memory_order_relaxed)) {
                if (chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now() - t0).count() >= ms_limit) {
                    stop_flag.store(true); break;
                }
                fill(in_s.begin(), in_s.end(), 0); fill(deg_in.begin(), deg_in.end(), 0);
                fill(tabu_add.begin(), tabu_add.end(), 0); fill(tabu_rem.begin(), tabu_rem.end(), 0);
                int E = 0, cur_m = 0;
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
                for (int step = 1; no_imp < 14000 && !stop_flag.load(memory_order_relaxed); step++) {
                    lsteps++;
                    if ((step & 255) == 0 && chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now() - t0).count() >= ms_limit) {
                        stop_flag.store(true); break;
                    }
                    if (E < best_loc) { best_loc = E; no_imp = 0; } else no_imp++;
                    if (E < global_min_E.load(memory_order_relaxed)) {
                        lock_guard<mutex> lk(mtx);
                        if (E < global_min_E.load()) {
                            global_min_E.store(E); best_in = in_s;
                            if (E == 0) { stop_flag.store(true); break; }
                        }
                    }
                    if (E == 0) break;
                    in_conf.clear();
                    for (int u = 0; u < N; u++) if (in_s[u] && deg_in[u] > 0) in_conf.push_back(u);
                    if (in_conf.empty()) break;
                    int min_d = 1e9;
                    for (int v = 0; v < N; v++) if (!in_s[v] && deg_in[v] < min_d) min_d = deg_in[v];
                    int thresh = min_d + 1;
                    out_cands.clear();
                    for (int v = 0; v < N; v++) if (!in_s[v] && deg_in[v] <= thresh) out_cands.push_back(v);
                    int bu = -1, bv = -1, bde = 1e9, tc = 0;
                    for (int u : in_conf) {
                        int du = deg_in[u]; bool utabu = (tabu_rem[u] > step);
                        const auto& u_bits = adj_bits[u];
                        for (int v : out_cands) {
                            int de = deg_in[v] - du;
                            if (u_bits[v >> 6] & (1ULL << (v & 63))) de--;
                            if ((utabu || tabu_add[v] > step) && E + de >= best_loc) continue;
                            if (de < bde) { bde = de; bu = u; bv = v; tc = 1; }
                            else if (de == bde && rng.rint(++tc) == 0) { bu = u; bv = v; }
                        }
                    }
                    if (bu < 0) { bu = in_conf[rng.rint((int)in_conf.size())]; bv = out_cands[rng.rint((int)out_cands.size())]; }
                    int ten = 7 + rng.rint(14) + (int)in_conf.size() / 2;
                    tabu_add[bu] = step + ten; tabu_rem[bv] = step + ten;
                    rem_v(bu, E); add_v(bv, E);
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
        cpp_p = os.path.join(tmp_dir, "sf_graph_c2.cpp")
        with open(cpp_p, "w") as f: f.write(cpp_src)
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-pthread", cpp_p, "-o", sf_bin], check=True)

    # Build L = circ(1,3,6) and R = circ(1,6,3) and R2 = circ(1,1,4) on Z_7^3!
    V3 = list(product(range(7), repeat=3))
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    M_R = np.array([[1, 6, 3], [3, 1, 6], [6, 3, 1]], dtype=int)  # exact chiral mirror (alpha=33, avg_deg=7.92!)
    W_L = [p for p in V3 if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 < 5 for r in range(3))]
    W_R = [p for p in V3 if all((M_R[r,0]*p[0]+M_R[r,1]*p[1]+M_R[r,2]*p[2]) % 7 < 5 for r in range(3))]
    assert len(W_L) == 125 and len(W_R) == 125
    # Verify overlap between W_L and W_R!
    print(f"  3D chiral boxes: |W_L|={len(W_L)}, |W_R|={len(W_R)}, |W_L cap W_R|={len(set(W_L) & set(W_R))}", flush=True)

    # Precompute 3D adjacency within W_L, within W_R, and across (W_L, W_R) with shift s in Z_7^3!
    # In C_7^6 = C_7^3 ⊠ C_7^3: (x, y) ~ (x', y') iff d(x, x') <= 1 AND d(y, y') <= 1 (not both equal).
    # For each x in W_L (125v), assign layer orientation word[t] in {'L', 'R'} where t = (x_0 + x_1 + x_2) mod 7,
    # plus phase shift shift[t] = (c*t, 2*c*t, 3*c*t) mod 7!
    wL_arr = np.array(W_L, dtype=np.int32)
    wR_arr = np.array(W_R, dtype=np.int32)
    # Closed-neighborhood pairs in W_L (including self-pairs!)
    diff_x = np.minimum((wL_arr[:, None, :] - wL_arr[None, :, :]) % 7, (wL_arr[None, :, :] - wL_arr[:, None, :]) % 7)
    adj_x = (diff_x.max(axis=2) <= 1)  # (125, 125) incl diag!

    results = []
    # Compare 4 chiral switching schedules on the 15,625v bilayer!
    schedules = [
        ("Periodic_LLLLLLL_no_shift", "LLLLLLL", [0]*7),
        ("Periodic_LLLLLLL_linear_shift", "LLLLLLL", [0, 1, 2, 3, 4, 5, 6]),
        ("Alternating_LRLRLRL_shift", "LRLRLRL", [0, 1, 2, 3, 4, 5, 6]),
        ("Sturmian_LRLLRLR_fib_shift", "LRLLRLR", [0, 1, 1, 2, 3, 5, 1]),  # Fibonacci mod 7!
        ("Sturmian_LRLLRLR_no_shift", "LRLLRLR", [0]*7),
    ]
    for name, word, ph in schedules:
        # Build Y_x (125 points in Z_7^3) for each x_i in 0..124!
        Y_list = []
        for x in W_L:
            t = (x[0] + x[1] + x[2]) % 7
            base = wL_arr if word[t] == 'L' else wR_arr
            s = ph[t]
            sh = np.array([s, (2 * s) % 7, (3 * s) % 7], dtype=np.int32)
            Y_list.append((base + sh[None, :]) % 7)
        # Count edges & build graph (N = 15,625)!
        # Note: (xi, yi) ~ (xj, yj) iff adj_x[xi, xj] and d_3(Y[xi][yi], Y[xj][yj]) <= 1!
        # Fast vectorized edge build over pairs (xi <= xj) with adj_x[xi, xj]!
        eu_l, ev_l = [], []
        for xi in range(125):
            Yi = Y_list[xi]
            nbr_xs = np.nonzero(adj_x[xi])[0]
            for xj in nbr_xs:
                if xj < xi:
                    continue
                Yj = Y_list[xj]
                df = np.minimum((Yi[:, None, :] - Yj[None, :, :]) % 7, (Yj[None, :, :] - Yi[:, None, :]) % 7)
                ad = (df.max(axis=2) <= 1)
                if xi == xj:
                    ad = np.triu(ad, k=1)
                us, vs = np.nonzero(ad)
                eu_l.append(xi * 125 + us)
                ev_l.append(xj * 125 + vs)
        eu = np.concatenate(eu_l)
        ev = np.concatenate(ev_l)
        ne = len(eu)
        avg_d = 2.0 * ne / 15625.0
        # Quick cold Superfluid Tabu probe at M = 1,090 & 1,095 & 1,100 (8s on 4 threads -> fast comparison!)
        gp = os.path.join(tmp_dir, f"chiral_{name}.g")
        with open(gp, "w") as f:
            f.write(f"15625 {ne}\n")
            for u, v in zip(eu.tolist(), ev.tolist()):
                f.write(f"{u} {v}\n")
        op = os.path.join(tmp_dir, f"chiral_{name}_1090.out")
        r = subprocess.run([sf_bin, gp, op, "1090", "4", "8000"], capture_output=True, text=True, check=True)
        out_line = r.stdout.strip()
        print(f"  [{name:30s}] |E|={ne:7,d}, avg_deg={avg_d:6.2f} | Cold M=1090: {out_line}", flush=True)
        rec = {"name": name, "word": word, "phases": ph, "edges": ne, "avg_deg": round(avg_d, 3), "cold_1090": out_line}
        # If M=1090 hits E=0 (or <= 5), push immediately to 1,095 -> 1,100 -> 1,110!
        if "min_E=0" in out_line:
            for tgt in [1095, 1100, 1110]:
                op2 = os.path.join(tmp_dir, f"chiral_{name}_{tgt}.out")
                r2 = subprocess.run([sf_bin, gp, op2, str(tgt), "4", "10000"], capture_output=True, text=True, check=True)
                print(f"    -> PUSH M={tgt}: {r2.stdout.strip()}", flush=True)
                rec[f"cold_{tgt}"] = r2.stdout.strip()
                if "min_E=0" not in r2.stdout:
                    break
        results.append(rec)
    return results


def test_sturmian_edge_scaling_d7_d8():
    """Analytically compare periodic vs Sturmian/Fibonacci chiral bilayer sparsity & edge density at d=6, 7, 8!"""
    # Exact average degree of (W_L x W_L) vs (W_L x_Sturm W_{L/R}) for 3+3 (d=6), 3+4 (d=7), 4+4 (d=8)!
    V3 = list(product(range(7), repeat=3))
    M_L3 = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    M_R3 = np.array([[1, 6, 3], [3, 1, 6], [6, 3, 1]], dtype=int)
    W_L3 = np.array([p for p in V3 if all((M_L3[r,0]*p[0]+M_L3[r,1]*p[1]+M_L3[r,2]*p[2]) % 7 < 5 for r in range(3))], dtype=np.int32)
    W_R3 = np.array([p for p in V3 if all((M_R3[r,0]*p[0]+M_R3[r,1]*p[1]+M_R3[r,2]*p[2]) % 7 < 5 for r in range(3))], dtype=np.int32)
    # Cross-layer edge density: count pairs (y in W_L3, y' in W_R3 + s) with d_3(y, y') <= 1!
    def pair_density(A, B):
        df = np.minimum((A[:, None, :] - B[None, :, :]) % 7, (B[None, :, :] - A[:, None, :]) % 7)
        return int((df.max(axis=2) <= 1).sum())
    d_LL = pair_density(W_L3, W_L3)
    d_LR_best = min((pair_density(W_L3, (W_R3 + np.array([a, b, c])) % 7), (a, b, c))
                    for a in range(7) for b in range(7) for c in range(7))
    d_LL_best_shift = min((pair_density(W_L3, (W_L3 + np.array([a, b, c])) % 7), (a, b, c))
                          for a in range(7) for b in range(7) for c in range(7) if (a, b, c) != (0, 0, 0))
    print(f"\n=== 2. CROSS-LAYER BILAYER INTERFERENCE (d=3 Chiral Blocks, 125x125 = 15,625 pairs) ===", flush=True)
    print(f"  Same-box L-L (shift=0):       {d_LL:4d} closed-nbr pairs (avg {d_LL/125:.2f})", flush=True)
    print(f"  Min-collision L-L (shifted):  {d_LL_best_shift[0]:4d} at shift={d_LL_best_shift[1]} (avg {d_LL_best_shift[0]/125:.2f})", flush=True)
    print(f"  Min-collision L-R (chiral!):  {d_LR_best[0]:4d} at shift={d_LR_best[1]} (avg {d_LR_best[0]/125:.2f})", flush=True)

    # Same check for d=4 W_5555 (625v) and its chiral mirror W_5555^R!
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json") as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k4 = []
    for nv in n4:
        h = Counter(sum(nv[k]*p[k] for k in range(4)) % 7 for p in p108)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        k4.append({r for r in range(7) if r not in (b2, (b2+1)%7)})
    W4_L = np.array([p for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in k4[i] for i in range(4))], dtype=np.int32)
    # Chiral mirror: reverse coords (x3, x2, x1, x0) and negate x0!
    W4_R = np.stack([(-W4_L[:, 3]) % 7, W4_L[:, 2], W4_L[:, 1], W4_L[:, 0]], axis=1)
    d4_LL = pair_density(W4_L, W4_L)
    # Sample 49 shifts for L-L and L-R at d=4
    best4_LL = (d4_LL, (0, 0, 0, 0))
    best4_LR = (9999999, None)
    for s0 in range(7):
        for s1 in range(7):
            sh = np.array([s0, s1, (s0 + 2*s1) % 7, (3*s0 + s1) % 7], dtype=np.int32)
            v_lr = pair_density(W4_L, (W4_R + sh[None, :]) % 7)
            if v_lr < best4_LR[0]: best4_LR = (v_lr, tuple(int(z) for z in sh))
            if s0 or s1:
                v_ll = pair_density(W4_L, (W4_L + sh[None, :]) % 7)
                if v_ll < best4_LL[0]: best4_LL = (v_ll, tuple(int(z) for z in sh))
    print(f"=== 3. CROSS-LAYER BILAYER INTERFERENCE (d=4 Chiral Blocks W_5555, 625x625 = 390,625 pairs -> d=7 & d=8!) ===", flush=True)
    print(f"  Same-box L4-L4 (shift=0):     {d4_LL:6d} closed-nbr pairs (avg {d4_LL/625:.2f})", flush=True)
    print(f"  Min-collision L4-L4 shifted:  {best4_LL[0]:6d} at shift={best4_LL[1]} (avg {best4_LL[0]/625:.2f})", flush=True)
    print(f"  Min-collision L4-R4 chiral:   {best4_LR[0]:6d} at shift={best4_LR[1]} (avg {best4_LR[0]/625:.2f})", flush=True)
    return {
        "d3_LL_0": d_LL, "d3_LL_min_shift": [d_LL_best_shift[0], list(d_LL_best_shift[1])],
        "d3_LR_min_chiral": [d_LR_best[0], list(d_LR_best[1])],
        "d4_LL_0": d4_LL, "d4_LL_min_shift": [best4_LL[0], list(best4_LL[1])],
        "d4_LR_min_chiral": [best4_LR[0], list(best4_LR[1])],
    }


def main():
    t0 = time.time()
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb2"
    os.makedirs(tmp_dir, exist_ok=True)

    print("=== 1. APERIODIC CHIRAL (STURMIAN/FIBONACCI) 3+3 BILAYER SWITCHING AT d=6 ===", flush=True)
    d6_res = test_sturmian_bilayer_d6(tmp_dir)
    cross_res = test_sturmian_edge_scaling_d7_d8()

    out_p = os.path.join(c2_dir, "wb_c2_b1_aperiodic_chiral_bilayer.json")
    with open(out_p, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "d6_bilayers": d6_res, "cross_layer_interference": cross_res}, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
