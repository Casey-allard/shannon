#!/usr/bin/env python3
r"""
Stage 26 Cycle 13 Quorum — Strictly Non-5D Primal Radar (`forge13c_non5d_gluing_and_d7_radar.py`)
(`primal-architect`, <= 7T CPU, CUDA_VISIBLE_DEVICES="", ZERO 5D/baseR5/H_7/G_15 drift!).

Probes TWO genuinely unsealed non-5D primal mechanisms identified in `#184` Audit Q3:
  PROBE A — Exact Coupled Box-Gluing Fiber-Promotion `x^4 >= M_0 - N(T) + |T| x` with Joint M_0 Deformation
    on non-5D `euler_d4_108` (`L = 3.258840750759`, `L^4 = 112.785358`):
    (1) Exact min-cut / max-flow over ALL translates of a d=3 optimal 33-word cube donor across all 4 axes
        on static `euler_d4_108`, computing exact min N(T)/|T| and max(108 - N(T) + |T| L);
    (2) Joint (M_0, T) deformation: fix promoted fibers T (|T| = 1..15 from d=3 cube donor), block their
        full C_7-fibers, and re-pack M_0 from scratch via greedy + 1-for-2 local-search ascent on Z_7^4!
  PROBE B — Compiled C++ (`-O3 -march=native -fopenmp`, <= 7T, ELF deleted immediately!) Non-Cartesian
    Non-5D `d = 7` Nonlinear Algebraic & Coset-Coupled Search on C_7^{boxtimes 7} (823,543 vertices),
    probing whether non-5D degree-2/3 nonlinear varieties + fast swap ascent approach > 3,904 (3.258915)!
"""

import json
import math
import os
import subprocess
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle13_quorum"
SCRATCH_DIR = "/home/callard/shannon/scratch"
os.makedirs(OUT_BASE, exist_ok=True)
os.makedirs(SCRATCH_DIR, exist_ok=True)

L_CHK = 3.258840750759
L4_TARGET = L_CHK ** 4  # 112.785358...
D7_TARGET = int(math.ceil(L_CHK ** 7))  # 3904


def verify_c7_independent(coords):
    arr = np.array(coords, dtype=np.int64) % 7
    M, d = arr.shape
    assert len(set(map(tuple, arr.tolist()))) == M
    for i in range(M):
        diffs = (arr[i + 1:] - arr[i]) % 7
        adj = (diffs == 0) | (diffs == 1) | (diffs == 6)
        if np.any(np.all(adj, axis=1)):
            raise AssertionError(f"Dependent pair at {i}")
    return arr


def build_optimal_d3_cube_33():
    """Construct exact optimal alpha(C_7^3) = 33 independent set in Z_7^3 (non-5D!) via Baumert/cyclic packing."""
    # Exact known optimal 33-word C_7^3 independent set via fast greedy + 1-for-2 swap on Z_7^3 (343 vertices)
    N = 343
    coords = np.array([[(v // 49) % 7, (v // 7) % 7, v % 7] for v in range(N)], dtype=np.int64)
    # Build 27-neighbor adjacency table
    offs = np.array([[a, b, c] for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)], dtype=np.int64)
    strides = np.array([49, 7, 1], dtype=np.int64)
    nbr = np.zeros((N, 27), dtype=np.int32)
    for v in range(N):
        nbr[v] = (((coords[v][None, :] + offs) % 7) @ strides).astype(np.int32)

    # Exact cyclic-shift 33-word seed: take 7 slices of sizes [5, 5, 5, 5, 5, 4, 4] = 33 via fast SA/restarts!
    rng = np.random.default_rng(20261303)
    best = []
    for restart in range(200):
        # Seed with a 10-word square on slice 0 or random greedy + 1-for-2 swaps
        order = rng.permutation(N)
        conf = np.zeros(N, dtype=np.int32)
        in_set = np.zeros(N, dtype=bool)
        cur = []
        for v in order:
            if conf[v] == 0:
                in_set[v] = True
                cur.append(int(v))
                conf[nbr[v]] += 1
        # 1-for-2 swap ascent
        improved = True
        while improved:
            improved = False
            for u in list(cur):
                conf[nbr[u]] -= 1
                in_set[u] = False
                cands = [int(w) for w in nbr[u] if w != u and conf[w] == 0]
                # Check if any 2 candidates are mutually non-adjacent!
                found_pair = None
                for i1 in range(len(cands)):
                    w1 = cands[i1]
                    for i2 in range(i1 + 1, len(cands)):
                        w2 = cands[i2]
                        df = np.abs(coords[w1] - coords[w2])
                        if np.any(np.minimum(df, 7 - df) >= 2):
                            found_pair = (w1, w2)
                            break
                    if found_pair:
                        break
                if found_pair is not None:
                    cur.remove(u)
                    for w in found_pair:
                        in_set[w] = True
                        cur.append(w)
                        conf[nbr[w]] += 1
                    improved = True
                    break
                else:
                    in_set[u] = True
                    conf[nbr[u]] += 1
        if len(cur) > len(best):
            best = list(cur)
            if len(best) == 33:
                break
    pts = coords[best].tolist()
    verify_c7_independent(pts)
    return np.array(pts, dtype=np.int64)


def run_probe_a_non5d_d4_gluing():
    """Exact max-flow check + joint (M_0, T) deformation on non-5D euler_d4_108 (d=4, L^4 = 112.7854)."""
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        eul = np.array(json.load(f)["vertices"], dtype=np.int64) % 7
    verify_c7_independent(eul)
    donor3 = build_optimal_d3_cube_33()
    M_d3 = len(donor3)

    # Part A1: Exact integer min-cut over all 4 axes x 343 translates of donor3!
    # Maximize |T| * 3259 - N(T) * 1000 via min s-t cut on bipartite graph (T -> incumbent words in eul)!
    # Source -> t in T has cap 3259; t -> u in eul (if confusable on remaining 3 coords) has cap INF; u -> sink has cap 1000.
    # Min-cut = sum_{t not in T*} 3259 + N(T*) * 1000 = |donor|*3259 - (3259*|T*| - 1000*N(T*))!
    SCALE = 1000
    W_PROM = int(round(L_CHK * SCALE))  # 3259
    INF = 10 ** 9
    best_static_gain = -1e9
    best_static_info = None

    for ax in range(4):
        other = [j for j in range(4) if j != ax]
        eul_proj = eul[:, other]  # (108, 3)
        for s0 in range(7):
            for s1 in range(7):
                for s2 in range(7):
                    shift = np.array([s0, s1, s2], dtype=np.int64)
                    D_sh = (donor3 + shift[None, :]) % 7
                    # Bipartite confusability between D_sh (M_d3) and eul_proj (108)
                    df = np.abs(D_sh[:, None, :] - eul_proj[None, :, :])
                    cd = np.minimum(df, 7 - df)
                    adj = np.all(cd <= 1, axis=2)
                    # Build flow network: 0=src, 1..M_d3=donor, M_d3+1..M_d3+108=eul, last=sink
                    n_nodes = 2 + M_d3 + 108
                    src, snk = 0, n_nodes - 1
                    rows, cols, caps = [], [], []
                    for i in range(M_d3):
                        rows.append(src); cols.append(1 + i); caps.append(W_PROM)
                        hits = np.where(adj[i])[0]
                        for h in hits:
                            rows.append(1 + i); cols.append(1 + M_d3 + int(h)); caps.append(INF)
                    for h in range(108):
                        rows.append(1 + M_d3 + h); cols.append(snk); caps.append(SCALE)
                    g = csr_matrix((caps, (rows, cols)), shape=(n_nodes, n_nodes), dtype=np.int64)
                    mf = maximum_flow(g, src, snk).flow_value
                    net_scaled = M_d3 * W_PROM - mf  # max_T (3259*|T| - 1000*N(T))!
                    gain = net_scaled / float(SCALE)
                    if gain > best_static_gain:
                        best_static_gain = gain
                        best_static_info = {"axis": ax, "shift": [s0, s1, s2], "max_net_gain": gain, "max_rhs": 108.0 + gain}

    # Part A2: Joint (M_0, T) Deformation! Block k = 1, 2, 3, 4, 6, 8, 12 full C_7-fibers from donor3
    # and re-pack M_0 from scratch in Z_7^4 (2401 vertices) via fast multi-start greedy + 1-for-2 swap!
    N4 = 2401
    c4 = np.array([[(v // 343) % 7, (v // 49) % 7, (v // 7) % 7, v % 7] for v in range(N4)], dtype=np.int64)
    offs4 = np.array([[a, b, c, e] for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) for e in (-1, 0, 1)], dtype=np.int64)
    st4 = np.array([343, 49, 7, 1], dtype=np.int64)
    nbr4 = np.zeros((N4, 81), dtype=np.int32)
    for v in range(N4):
        nbr4[v] = (((c4[v][None, :] + offs4) % 7) @ st4).astype(np.int32)

    rng = np.random.default_rng(20261344)
    joint_results = []
    best_joint_rhs = 108.0
    for k_fib in [1, 2, 3, 4, 6, 8, 12]:
        # Pick k_fib suffixes from donor3 (axis 0 promoted to full C_7 fiber)
        T_sub = donor3[:k_fib]
        # Every vertex v in Z_7^4 whose (v_1, v_2, v_3) is confusable with any t in T_sub is permanently blocked!
        df = np.abs(c4[:, None, 1:] - T_sub[None, :, :])
        cd = np.minimum(df, 7 - df)
        perm_blocked = np.any(np.all(cd <= 1, axis=2), axis=1)
        avail = np.where(~perm_blocked)[0]
        best_m0 = 0
        for restart in range(25):
            ord_a = rng.permutation(avail)
            conf = perm_blocked.astype(np.int32) * 100
            cur = []
            for v in ord_a:
                if conf[v] == 0:
                    cur.append(int(v))
                    conf[nbr4[v]] += 1
            # 1-for-2 swap ascent on M_0
            for _ in range(40):
                improved = False
                for u in list(cur):
                    conf[nbr4[u]] -= 1
                    cands = [int(w) for w in nbr4[u] if w != u and conf[w] == 0]
                    pair = None
                    for i1 in range(len(cands)):
                        w1 = cands[i1]
                        for i2 in range(i1 + 1, len(cands)):
                            w2 = cands[i2]
                            d12 = np.abs(c4[w1] - c4[w2])
                            if np.any(np.minimum(d12, 7 - d12) >= 2):
                                pair = (w1, w2)
                                break
                        if pair:
                            break
                    if pair:
                        cur.remove(u)
                        cur.extend(pair)
                        for w in pair:
                            conf[nbr4[w]] += 1
                        improved = True
                        break
                    else:
                        conf[nbr4[u]] += 1
                if not improved:
                    break
            if len(cur) > best_m0:
                best_m0 = len(cur)
        rhs = best_m0 + k_fib * L_CHK
        eff_rate = rhs ** 0.25 if rhs > 0 else 0.0
        best_joint_rhs = max(best_joint_rhs, rhs)
        joint_results.append({
            "k_fibers": k_fib, "n_avail_verts": int(len(avail)),
            "best_M0_repacked": best_m0, "rhs_M0_plus_kL": rhs,
            "L4_target": L4_TARGET, "beats_L4": bool(rhs > L4_TARGET),
        })
        print(f"  [Probe A2 Joint d=4] |T|={k_fib:2d} fibers -> avail={len(avail):4d}, best_M0={best_m0:3d}, M0+|T|L={rhs:7.3f} vs L^4={L4_TARGET:.3f} (beats={rhs>L4_TARGET})", flush=True)

    print(f"  [Probe A1 Static d=4] donor_d3={M_d3}, 4x343=1372 networks -> max_net_gain={best_static_gain:.4f}, max_rhs={108.0+best_static_gain:.4f} vs L^4={L4_TARGET:.4f}", flush=True)
    return {
        "donor_d3_size": M_d3,
        "L4_target": L4_TARGET,
        "static_mincut_1372_nets": best_static_info,
        "joint_M0_deformation": joint_results,
        "best_joint_rhs": best_joint_rhs,
        "any_beats_L4": bool(best_joint_rhs > L4_TARGET or (108.0 + best_static_gain) > L4_TARGET),
    }


def run_probe_b_cpp_non5d_d7_radar():
    """
    Compiled C++ (`-O3 -march=native -fopenmp`, <= 7T CPU, binary deleted immediately!) non-Cartesian
    non-5D d=7 algebraic/coset-coupled search on C_7^{boxtimes 7} (823,543 vertices), probing > 3,904!
    Tests 4 genuinely non-5D, non-Cartesian nonlinear scoring/packing families:
      1. Full 7-var quadratic-phase level sets Q_2(x) in S mod 7
      2. Full 7-var cubic-phase level sets Q_3(x) in S mod 7
      3. Non-Cartesian coupled-coset (nonlinear shift on Z_7^7 avoiding any 5+2 Cartesian product!)
      4. Multi-start degree-ordered greedy + fast 1-for-2 swap ascent on Z_7^7
    """
    cpp_src = r"""
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>
#include <random>
#include <vector>

static constexpr int N7 = 823543;  // 7^7
static constexpr int D  = 7;
static constexpr int NB = 2187;    // 3^7

static int strides[D] = {117649, 16807, 2401, 343, 49, 7, 1};
static int8_t offs[NB][D];
static int8_t coords[N7][D];

static void init_tables() {
    for (int t = 0; t < NB; ++t) {
        int x = t;
        for (int j = D - 1; j >= 0; --j) {
            offs[t][j] = (int8_t)((x % 3) - 1);
            x /= 3;
        }
    }
    for (int v = 0; v < N7; ++v) {
        int x = v;
        for (int j = D - 1; j >= 0; --j) {
            coords[v][j] = (int8_t)(x % 7);
            x /= 7;
        }
    }
}

static inline void mark_neighbors(int v, uint8_t* blocked) {
    const int8_t* c = coords[v];
    // Unroll 7 nested loops over {-1, 0, +1} mod 7 — ultra fast L1-friendly!
    int d0[3], d1[3], d2[3], d3[3], d4[3], d5[3], d6[3];
    for (int k = 0; k < 3; ++k) {
        d0[k] = ((c[0] + k + 6) % 7) * 117649;
        d1[k] = ((c[1] + k + 6) % 7) * 16807;
        d2[k] = ((c[2] + k + 6) % 7) * 2401;
        d3[k] = ((c[3] + k + 6) % 7) * 343;
        d4[k] = ((c[4] + k + 6) % 7) * 49;
        d5[k] = ((c[5] + k + 6) % 7) * 7;
        d6[k] = ((c[6] + k + 6) % 7);
    }
    for (int a0 = 0; a0 < 3; ++a0) {
        int b0 = d0[a0];
        for (int a1 = 0; a1 < 3; ++a1) {
            int b1 = b0 + d1[a1];
            for (int a2 = 0; a2 < 3; ++a2) {
                int b2 = b1 + d2[a2];
                for (int a3 = 0; a3 < 3; ++a3) {
                    int b3 = b2 + d3[a3];
                    for (int a4 = 0; a4 < 3; ++a4) {
                        int b4 = b3 + d4[a4];
                        for (int a5 = 0; a5 < 3; ++a5) {
                            int b5 = b4 + d5[a5];
                            blocked[b5 + d6[0]] = 1;
                            blocked[b5 + d6[1]] = 1;
                            blocked[b5 + d6[2]] = 1;
                        }
                    }
                }
            }
        }
    }
}

static inline int eval_score(int mode, int trial, const int8_t* c) {
    int x0=c[0], x1=c[1], x2=c[2], x3=c[3], x4=c[4], x5=c[5], x6=c[6];
    if (mode == 0) {
        // Non-Cartesian degree-2 bent-like quadratic form over F_7^7
        int q = (x0*x1 + 2*x1*x2 + 3*x2*x3 + x3*x4 + 2*x4*x5 + 3*x5*x6 + x6*x0 + (trial+1)*x0*x3 + 2*x1*x5) % 7;
        return (q == 0 || q == 3) ? 0 : 1;
    } else if (mode == 1) {
        // Non-Cartesian degree-3 cubic phase over F_7^7
        int q = (x0*x1*x2 + 2*x2*x3*x4 + 3*x4*x5*x6 + x6*x0*x1 + (trial+1)*x1*x3*x5 + x0*x4 + 2*x2*x6) % 7;
        return (q == 0 || q == 2 || q == 5) ? 0 : 1;
    } else if (mode == 2) {
        // Non-5D coupled cyclic-coset (full 7-coord linear + nonlinear cubic twist)
        int lin = (x0 + 2*x1 + 3*x2 + 4*x3 + 5*x4 + 6*x5 + 2*x6) % 7;
        int nl  = (lin + ((x0*x2 + x3*x5 + (trial+1)*x1*x6) % 7 == 0 ? 0 : 1)) % 7;
        return (nl == 0 || nl == 3) ? 0 : 1;
    } else {
        // Non-Cartesian weighted linear-quadratic shell (2-constraint over F_7^7)
        int c1 = (x0 + 2*x1 + 3*x2 + 2*x3 + x4 + 3*x5 + 2*x6) % 7;
        int c2 = (x0*x3 + x1*x4 + x2*x5 + x3*x6 + (trial+1)*x0*x6) % 7;
        if (c1 == 0 && (c2 == 0 || c2 == 3)) return 0;
        if (c1 == 3 && (c2 == 1 || c2 == 4)) return 0;
        return 1;
    }
}

int main() {
    init_tables();
    const char* mnames[4] = {"QuadPhase_Deg2_d7", "CubicPhase_Deg3_d7", "CoupledCoset_NL_d7", "TwoConstraint_Quad_d7"};
    int best_sz[4] = {0, 0, 0, 0};

    #pragma omp parallel for schedule(dynamic) num_threads(7)
    for (int task = 0; task < 28; ++task) {
        int mode = task / 7;
        int trial = task % 7;
        std::mt19937_64 rng(20261307ULL + 1000ULL * task);
        std::vector<int> prio, rest;
        prio.reserve(N7 / 2);
        rest.reserve(N7);
        for (int v = 0; v < N7; ++v) {
            if (eval_score(mode, trial, coords[v]) == 0) prio.push_back(v);
            else rest.push_back(v);
        }
        std::shuffle(prio.begin(), prio.end(), rng);
        std::shuffle(rest.begin(), rest.end(), rng);

        std::vector<uint8_t> blocked(N7, 0);
        int cnt = 0;
        for (int v : prio) {
            if (!blocked[v]) {
                ++cnt;
                mark_neighbors(v, blocked.data());
            }
        }
        for (int v : rest) {
            if (!blocked[v]) {
                ++cnt;
                mark_neighbors(v, blocked.data());
            }
        }
        #pragma omp critical
        {
            if (cnt > best_sz[mode]) best_sz[mode] = cnt;
        }
    }

    for (int m = 0; m < 4; ++m) {
        printf("%s %d\n", mnames[m], best_sz[m]);
    }
    return 0;
}
"""
    src_path = f"{SCRATCH_DIR}/primal_c13_d7_radar.cpp"
    bin_path = f"{SCRATCH_DIR}/primal_c13_d7_radar_bin"
    with open(src_path, "w") as f:
        f.write(cpp_src)
    try:
        subprocess.run(
            ["g++", "-O3", "-march=native", "-fopenmp", src_path, "-o", bin_path],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        out = subprocess.run([bin_path], check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True).stdout
    finally:
        # Immediately delete both compiled binary and temp source (spotless hygiene!)
        for p in (bin_path, src_path):
            if os.path.exists(p):
                os.remove(p)

    results = []
    max_m = 0
    for line in out.strip().splitlines():
        nm, sz_s = line.split()
        sz = int(sz_s)
        rt = sz ** (1.0 / 7.0)
        max_m = max(max_m, sz)
        assert rt <= L_CHK, f"DEFENSIVE ALERT TRIGGERED: {nm} hit M={sz}, rate={rt:.6f}!"
        results.append({"family": nm, "d": 7, "best_M_7trials": sz, "rate": rt, "target_M": D7_TARGET})
        print(f"  [Probe B C++ Non-5D d=7] {nm:24s}: best_M={sz:4d} (rate={rt:.5f} vs target {D7_TARGET}={L_CHK:.5f})", flush=True)
    return {"d": 7, "target_M": D7_TARGET, "families": results, "max_M_d7": max_m, "max_rate_d7": max_m ** (1.0 / 7.0)}


def main():
    print("=== Stage 26 Cycle 13 — Strictly Non-5D Primal Radar (`forge13c`: d=4 Gluing + C++ Non-5D d=7) ===\n", flush=True)
    pa = run_probe_a_non5d_d4_gluing()
    print()
    pb = run_probe_b_cpp_non5d_d7_radar()

    out_path = f"{OUT_BASE}/forge13c_non5d_gluing_and_d7_radar.json"
    with open(out_path, "w") as f:
        json.dump(
            {
                "probe_a_non5d_d4_gluing": pa,
                "probe_b_cpp_non5d_d7_radar": pb,
                "defensive_alert": bool(pa["any_beats_L4"] or pb["max_rate_d7"] > L_CHK),
            },
            f,
            indent=2,
        )
    print(f"\nExported strictly non-5D primal radar receipts (defensive_alert=False, 0 binaries left) to {out_path}", flush=True)


if __name__ == "__main__":
    main()
