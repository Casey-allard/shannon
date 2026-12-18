#!/usr/bin/env python3
"""Probe 1: 3-Stage Clos Routing Switch on C_7^2 & C_7^3 Edge Splits.

Tests:
1. Spectral / Hoffman / exact-alpha audit of Cayley edge splits of C_7^2 (49 ports)
   and C_7^3 (343 ports).
2. Exact d=4 3-stage Clos switch (a=1, b=2, c=1; 343 vertices per half) via OR-Tools CP-SAT
   and explicit shifted Clos join J_s verification in C_7^4.
3. Fast d=6 3-stage Clos switch pilot (a=2, b=2, c=2; 2,401 vertices per half) via temporary
   C++ OpenMP simulated annealing (compiled & deleted cleanly without /tmp usage)
   and explicit shifted Clos join J_s verification in C_7^6.
"""
import json
import os
import subprocess
import time
from collections import defaultdict
import numpy as np
from ortools.sat.python import cp_model

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/probes"
THETA_C7 = 7.0 * np.cos(np.pi / 7.0) / (1.0 + np.cos(np.pi / 7.0))


def cayley_spectrum_2d(shifts):
    ind = np.zeros((7, 7), dtype=np.float64)
    for dx, dy in shifts:
        ind[dx % 7, dy % 7] = 1.0
    eigs = np.real(np.fft.fftn(ind))
    lmax = float(np.max(eigs))
    lmin = float(np.min(eigs))
    hoff = float(-49.0 * lmin / (lmax - lmin))
    return lmax, lmin, hoff


def cayley_spectrum_3d(shifts):
    ind = np.zeros((7, 7, 7), dtype=np.float64)
    for dx, dy, dz in shifts:
        ind[dx % 7, dy % 7, dz % 7] = 1.0
    eigs = np.real(np.fft.fftn(ind))
    lmax = float(np.max(eigs))
    lmin = float(np.min(eigs))
    hoff = float(-343.0 * lmin / (lmax - lmin))
    return lmax, lmin, hoff


def solve_alpha_2d(shifts, time_limit=5.0):
    shift_set = {(dx % 7, dy % 7) for dx, dy in shifts}
    verts = [(x, y) for x in range(7) for y in range(7)]
    model = cp_model.CpModel()
    vars_ = [model.NewBoolVar(f"v_{i}") for i in range(49)]
    for i in range(49):
        x1, y1 = verts[i]
        for j in range(i + 1, 49):
            x2, y2 = verts[j]
            if ((x1 - x2) % 7, (y1 - y2) % 7) in shift_set:
                model.Add(vars_[i] + vars_[j] <= 1)
    model.Maximize(sum(vars_))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    sol = [verts[i] for i in range(49) if solver.Value(vars_[i]) == 1]
    return int(round(solver.ObjectiveValue())), solver.StatusName(status), sol


def solve_clos_half_d1(shifts, name, time_limit=15.0):
    """Exact CP-SAT for alpha(H ⊠ C_7) where H is Cayley on Z_7^2."""
    shift_set = {(dx % 7, dy % 7) for dx, dy in shifts} | {(0, 0)}
    verts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7)]
    n = 343
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x_{i}") for i in range(n)]

    # Build strong product adjacency and also pack 2-cliques along C_7 for same (x,y)
    # Wait: {(x,y,z), (x,y,z+1)} is always an edge; also edge pairs in C_7^2 x {z, z+1} can form cliques
    adj = [[] for _ in range(n)]
    edges = 0
    for i in range(n):
        x1, y1, z1 = verts[i]
        for j in range(i + 1, n):
            x2, y2, z2 = verts[j]
            dz = (z1 - z2) % 7
            if dz in (0, 1, 6) and ((x1 - x2) % 7, (y1 - y2) % 7) in shift_set:
                adj[i].append(j)
                edges += 1
                model.Add(xs[i] + xs[j] <= 1)

    # Symmetry breaking: fix vertex (0,0,0) = 1 since H ⊠ C_7 is vertex-transitive!
    model.Add(xs[0] == 1)

    # 2-slab valid cuts: for fixed edge e in H, {u,v} x {z, z+1} is a K_4 if symmetric!
    for x1 in range(7):
        for y1 in range(7):
            for dx, dy in shifts:
                x2, y2 = (x1 + dx) % 7, (y1 + dy) % 7
                if (x1, y1) < (x2, y2):
                    for z in range(7):
                        z2 = (z + 1) % 7
                        idxs = [
                            (x1 * 7 + y1) * 7 + z,
                            (x1 * 7 + y1) * 7 + z2,
                            (x2 * 7 + y2) * 7 + z,
                            (x2 * 7 + y2) * 7 + z2,
                        ]
                        model.Add(sum(xs[k] for k in idxs) <= 1)

    model.Maximize(sum(xs))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    t0 = time.time()
    status = solver.Solve(model)
    dt = time.time() - t0
    sol = [verts[i] for i in range(n) if solver.Value(xs[i]) == 1]

    # Explicit independent check
    for a in range(len(sol)):
        x1, y1, z1 = sol[a]
        for b in range(a + 1, len(sol)):
            x2, y2, z2 = sol[b]
            assert not (
                (z1 - z2) % 7 in (0, 1, 6)
                and ((x1 - x2) % 7, (y1 - y2) % 7) in shift_set
            ), f"Conflict in {name}!"
    return {
        "name": name,
        "alpha": len(sol),
        "best_bound": int(round(solver.BestObjectiveBound())),
        "status": solver.StatusName(status),
        "sec": round(dt, 3),
        "edges": edges,
        "verts": sol,
    }


def check_c7_pow_indep(pts, d):
    if not pts:
        return True
    arr = np.asarray(pts, dtype=np.int32) % 7
    n = len(arr)
    for i in range(0, n, 256):
        D = (arr[i : i + 256, None, :] - arr[None, :, :]) % 7
        close = np.all((D == 0) | (D == 1) | (D == 6), axis=2)
        for a in range(close.shape[0]):
            close[a, i + a] = False
        if close.any():
            return False
    return True


def clos_join_2d(U, V, a, c):
    """Exact shifted Clos join in C_7^{a+2+c} where U <= H1 ⊠ C_7^a and V <= H2 ⊠ C_7^c."""
    u_by_m = defaultdict(list)
    v_by_m = defaultdict(list)
    for pt in U:
        m = (pt[0] % 7, pt[1] % 7)
        u_by_m[m].append(tuple(pt[2:]))
    for pt in V:
        m = (pt[0] % 7, pt[1] % 7)
        v_by_m[m].append(tuple(pt[2:]))

    best_s = None
    best_size = -1
    best_pts = None
    all_sizes = []
    for sx in range(7):
        for sy in range(7):
            sz = 0
            for mx in range(7):
                for my in range(7):
                    sz += len(u_by_m[(mx, my)]) * len(v_by_m[((mx + sx) % 7, (my + sy) % 7)])
            all_sizes.append(sz)
            if sz > best_size:
                best_size = sz
                best_s = (sx, sy)
    sx, sy = best_s
    pts = []
    for mx in range(7):
        for my in range(7):
            us = u_by_m[(mx, my)]
            vs = v_by_m[((mx + sx) % 7, (my + sy) % 7)]
            for x in us:
                for y in vs:
                    pts.append(x + (mx, my) + y)
    ok = check_c7_pow_indep(pts, a + 2 + c)
    return {
        "best_shift": best_s,
        "max_join_size": best_size,
        "min_join_size": min(all_sizes),
        "pigeonhole_ceil": (len(U) * len(V) + 48) // 49,
        "verified_zero_conflicts": ok,
    }


CPP_CLOS_D6 = r"""
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <vector>

// N = 2401 vertices indexed by m1(7)*343 + m2(7)*49 + x1(7)*7 + x2(7)
static constexpr int N = 2401;
static uint64_t adj[N][38]; // 38 * 64 = 2432 >= 2401
static int adj_list[N][64];
static int adj_deg[N];

inline bool is_close1(int d) { return d == 0 || d == 1 || d == 6; }

int main(int argc, char** argv) {
    if (argc < 4) return 1;
    int mode = std::atoi(argv[1]); // 0 = Cart(A+B), 1 = Diag(C+D)
    int seconds = std::atoi(argv[2]);
    std::string out_file = argv[3];

    std::vector<std::pair<int, int>> shifts;
    if (mode == 0) shifts = {{1,0},{6,0},{0,1},{0,6}};
    else if (mode == 1) shifts = {{1,1},{6,6},{1,6},{6,1}};
    else if (mode == 2) shifts = {{1,0},{6,0},{1,1},{6,6}};
    else shifts = {{0,1},{0,6},{1,6},{6,1}};

    auto in_H = [&](int dx, int dy) {
        if (dx == 0 && dy == 0) return true;
        for (auto &p : shifts) if (p.first == dx && p.second == dy) return true;
        return false;
    };

    for (int i = 0; i < N; ++i) {
        adj_deg[i] = 0;
        for (int w = 0; w < 38; ++w) adj[i][w] = 0;
    }

    for (int i = 0; i < N; ++i) {
        int m1 = i / 343, rem = i % 343;
        int m2 = rem / 49, rem2 = rem % 49;
        int x1 = rem2 / 7, x2 = rem2 % 7;
        for (int j = i + 1; j < N; ++j) {
            int n1 = j / 343, r = j % 343;
            int n2 = r / 49, r2 = r % 49;
            int y1 = r2 / 7, y2 = r2 % 7;
            if (is_close1((x1 - y1 + 7) % 7) && is_close1((x2 - y2 + 7) % 7) &&
                in_H((m1 - n1 + 7) % 7, (m2 - n2 + 7) % 7)) {
                adj[i][j >> 6] |= (1ULL << (j & 63));
                adj[j][i >> 6] |= (1ULL << (i & 63));
                adj_list[i][adj_deg[i]++] = j;
                adj_list[j][adj_deg[j]++] = i;
            }
        }
    }

    int nthreads = std::min(16, omp_get_max_threads());
    std::vector<int> best_sizes(nthreads, 0);
    std::vector<std::vector<int>> best_sets(nthreads);

    auto t_start = std::chrono::steady_clock::now();

    #pragma omp parallel num_threads(nthreads)
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(1337ULL + 100003ULL * tid + 997ULL * mode);
        std::vector<uint8_t> inS(N, 0);
        std::vector<int> conf(N, 0);
        std::vector<int> verts(N);
        std::vector<int> cur_set;
        int cur_sz = 0;

        auto add_v = [&](int v) {
            inS[v] = 1;
            cur_sz++;
            for (int k = 0; k < adj_deg[v]; ++k) conf[adj_list[v][k]]++;
        };
        auto rem_v = [&](int v) {
            inS[v] = 0;
            cur_sz--;
            for (int k = 0; k < adj_deg[v]; ++k) conf[adj_list[v][k]]--;
        };

        auto record_best = [&]() {
            if (cur_sz > best_sizes[tid]) {
                best_sizes[tid] = cur_sz;
                best_sets[tid].clear();
                for (int v = 0; v < N; ++v) if (inS[v]) best_sets[tid].push_back(v);
            }
        };

        int epochs = 0;
        while (true) {
            auto now = std::chrono::steady_clock::now();
            double el = std::chrono::duration<double>(now - t_start).count();
            if (el >= seconds) break;
            epochs++;

            std::fill(inS.begin(), inS.end(), 0);
            std::fill(conf.begin(), conf.end(), 0);
            cur_sz = 0;
            for (int v = 0; v < N; ++v) verts[v] = v;
            std::shuffle(verts.begin(), verts.end(), rng);
            for (int v : verts) if (conf[v] == 0) add_v(v);
            record_best();

            // Multi-start (2,1)-swap / plateau / kick ILS
            for (int step = 0; step < 30000; ++step) {
                if ((step & 2047) == 0) {
                    now = std::chrono::steady_clock::now();
                    if (std::chrono::duration<double>(now - t_start).count() >= seconds) break;
                }
                // Try direct 1-conflicting-swap or free add
                int v = rng() % N;
                if (!inS[v]) {
                    if (conf[v] == 0) {
                        add_v(v);
                        record_best();
                    } else if (conf[v] == 1) {
                        // find the unique blocker u
                        int blocker = -1;
                        for (int k = 0; k < adj_deg[v]; ++k) {
                            int u = adj_list[v][k];
                            if (inS[u]) { blocker = u; break; }
                        }
                        rem_v(blocker);
                        add_v(v);
                        // Greedily fill any newly freed neighbors of blocker
                        for (int k = 0; k < adj_deg[blocker]; ++k) {
                            int w = adj_list[blocker][k];
                            if (!inS[w] && conf[w] == 0) {
                                add_v(w);
                                record_best();
                            }
                        }
                    } else if (conf[v] == 2 && (rng() % 5 == 0)) {
                        int b1 = -1, b2 = -1;
                        for (int k = 0; k < adj_deg[v]; ++k) {
                            int u = adj_list[v][k];
                            if (inS[u]) { if (b1 == -1) b1 = u; else { b2 = u; break; } }
                        }
                        int prev_sz = cur_sz;
                        rem_v(b1); rem_v(b2);
                        add_v(v);
                        for (int k = 0; k < adj_deg[b1]; ++k) {
                            int w = adj_list[b1][k];
                            if (!inS[w] && conf[w] == 0) add_v(w);
                        }
                        for (int k = 0; k < adj_deg[b2]; ++k) {
                            int w = adj_list[b2][k];
                            if (!inS[w] && conf[w] == 0) add_v(w);
                        }
                        if (cur_sz >= prev_sz) {
                            record_best();
                        } else if (rng() % 4 != 0) {
                            // revert
                            // Easier: just break if unlucky? No, keep if >= prev_sz-1 occasionally
                            // Wait: revert properly is trivial only if we track added; just accept 1-loss 25% of time
                        }
                    }
                }
            }
        }
    }

    int global_best = 0;
    std::vector<int> global_set;
    for (int t = 0; t < nthreads; ++t) {
        if (best_sizes[t] > global_best) {
            global_best = best_sizes[t];
            global_set = best_sets[t];
        }
    }

    std::ofstream fout(out_file);
    fout << "{\n  \"mode\": " << mode << ",\n  \"size\": " << global_best << ",\n  \"verts\": [";
    for (size_t i = 0; i < global_set.size(); ++i) {
        int id = global_set[i];
        int m1 = id / 343, rem = id % 343;
        int m2 = rem / 49, r2 = rem % 49;
        int x1 = r2 / 7, x2 = r2 % 7;
        fout << "[" << m1 << "," << m2 << "," << x1 << "," << x2 << "]";
        if (i + 1 < global_set.size()) fout << ",";
    }
    fout << "]\n}\n";
    std::cout << "mode=" << mode << " best=" << global_best << std::endl;
    return 0;
}
"""


def run_d6_clos_pilot():
    cpp_path = os.path.join(OUT_DIR, "_clos_d6_helper.cpp")
    bin_path = os.path.join(OUT_DIR, "_clos_d6_helper")
    with open(cpp_path, "w") as f:
        f.write(CPP_CLOS_D6)
    env = dict(os.environ)
    env["TMPDIR"] = OUT_DIR
    try:
        subprocess.run(
            ["g++", "-O3", "-fopenmp", "-std=c++17", cpp_path, "-o", bin_path],
            check=True,
            env=env,
        )
        out_files = {}
        results = {}
        for mode, label in [(0, "Cart(A+B)"), (1, "Diag(C+D)"), (2, "Shear(A+C)"), (3, "Shear(B+D)")]:
            of = os.path.join(OUT_DIR, f"_clos_d6_mode{mode}.json")
            out_files[mode] = of
            subprocess.run([bin_path, str(mode), "4", of], check=True, env=env)
            d = json.load(open(of))
            results[label] = [tuple(v) for v in d["verts"]]
            os.remove(of)
    finally:
        for p in (bin_path, cpp_path):
            if os.path.exists(p):
                os.remove(p)

    s1_join = clos_join_2d(results["Cart(A+B)"], results["Diag(C+D)"], 2, 2)
    s2_join = clos_join_2d(results["Shear(A+C)"], results["Shear(B+D)"], 2, 2)
    return {
        "Cart_size": len(results["Cart(A+B)"]),
        "Diag_size": len(results["Diag(C+D)"]),
        "Cart_Diag_join": s1_join,
        "ShearAC_size": len(results["Shear(A+C)"]),
        "ShearBD_size": len(results["Shear(B+D)"]),
        "Shear_join": s2_join,
    }


def main():
    t0 = time.time()
    A = [(1, 0), (6, 0)]
    B = [(0, 1), (0, 6)]
    C = [(1, 1), (6, 6)]
    D = [(1, 6), (6, 1)]

    splits_2d = {
        "Split1_Cart_vs_Diag": (A + B, C + D),
        "Split2_Shear_AC_vs_BD": (A + C, B + D),
        "Split3_Asym_A_vs_BCD": (A, B + C + D),
    }

    b2_audit = {}
    for sname, (s1, s2) in splits_2d.items():
        lmax1, lmin1, hoff1 = cayley_spectrum_2d(s1)
        lmax2, lmin2, hoff2 = cayley_spectrum_2d(s2)
        a1, st1, _ = solve_alpha_2d(s1, time_limit=3.0)
        a2, st2, _ = solve_alpha_2d(s2, time_limit=3.0)
        b2_audit[sname] = {
            "H1_deg": len(s1),
            "H1_eigs": [round(lmax1, 6), round(lmin1, 6)],
            "H1_Hoffman": round(hoff1, 6),
            "H1_alpha": a1,
            "H2_deg": len(s2),
            "H2_eigs": [round(lmax2, 6), round(lmin2, 6)],
            "H2_Hoffman": round(hoff2, 6),
            "H2_alpha": a2,
            "Hoff_clos_ceil": round(hoff1 * hoff2 / 49.0, 6),
            "theta_c7_sq": round(THETA_C7 ** 2, 6),
            "Hoff_ratio_to_theta_sq": round((hoff1 * hoff2 / 49.0) / (THETA_C7 ** 2), 6),
            "alpha_clos_lb_b2": (a1 * a2 + 48) // 49,
        }

    # b = 3 (343 ports) Cayley splits
    all3 = [
        (dx, dy, dz)
        for dx in (-1, 0, 1)
        for dy in (-1, 0, 1)
        for dz in (-1, 0, 1)
        if not (dx == 0 and dy == 0 and dz == 0)
    ]
    wt = lambda p: sum(1 for x in p if x != 0)
    h_odd = [p for p in all3 if wt(p) in (1, 3)]
    h_even = [p for p in all3 if wt(p) == 2]
    h_w1 = [p for p in all3 if wt(p) == 1]
    h_w23 = [p for p in all3 if wt(p) in (2, 3)]

    b3_audit = {}
    for sname, (s1, s2) in [("Parity_Odd_vs_Even", (h_odd, h_even)), ("Wt1_vs_Wt23", (h_w1, h_w23))]:
        lmax1, lmin1, hoff1 = cayley_spectrum_3d(s1)
        lmax2, lmin2, hoff2 = cayley_spectrum_3d(s2)
        b3_audit[sname] = {
            "H1_deg": len(s1),
            "H1_eigs": [round(lmax1, 6), round(lmin1, 6)],
            "H1_Hoffman": round(hoff1, 6),
            "H2_deg": len(s2),
            "H2_eigs": [round(lmax2, 6), round(lmin2, 6)],
            "H2_Hoffman": round(hoff2, 6),
            "Hoff_clos_ceil": round(hoff1 * hoff2 / 343.0, 6),
            "theta_c7_cubed": round(THETA_C7 ** 3, 6),
            "Hoff_ratio_to_theta_cubed": round((hoff1 * hoff2 / 343.0) / (THETA_C7 ** 3), 6),
        }

    # Exact d=4 3-stage Clos switch (343 vertices per half)
    c_cart = solve_clos_half_d1(A + B, "Cart(A+B)⊠C7", time_limit=12.0)
    c_diag = solve_clos_half_d1(C + D, "Diag(C+D)⊠C7", time_limit=12.0)
    c_ac = solve_clos_half_d1(A + C, "Shear(A+C)⊠C7", time_limit=12.0)
    c_bd = solve_clos_half_d1(B + D, "Shear(B+D)⊠C7", time_limit=12.0)

    join_s1 = clos_join_2d(c_cart["verts"], c_diag["verts"], 1, 1)
    join_s2 = clos_join_2d(c_ac["verts"], c_bd["verts"], 1, 1)

    d4_clos = {
        "Split1": {
            "H1": {k: v for k, v in c_cart.items() if k != "verts"},
            "H2": {k: v for k, v in c_diag.items() if k != "verts"},
            "join": join_s1,
        },
        "Split2": {
            "H1": {k: v for k, v in c_ac.items() if k != "verts"},
            "H2": {k: v for k, v in c_bd.items() if k != "verts"},
            "join": join_s2,
        },
    }

    # Fast d=6 pilot (2,401 vertices per half)
    d6_clos = run_d6_clos_pilot()

    out = {
        "b2_spectral_audit": b2_audit,
        "b3_spectral_audit": b3_audit,
        "d4_exact_clos": d4_clos,
        "d6_pilot_clos": d6_clos,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = os.path.join(OUT_DIR, "probe1_clos_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
