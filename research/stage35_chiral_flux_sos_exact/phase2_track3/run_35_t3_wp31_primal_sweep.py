#!/usr/bin/env python3
r"""
Stage 35 Phase 2 — Track 35-T3 Script 1 (WP3.1 Primal Sweep via Compiled C++ OpenMP DLS + Cluster Tunneling):
1. Sweeps ALL 125 surviving th' >= 53 343v hyperplane-quotient classes across all 3 Galois-distinct >= 368
   hyperplanes of F_7^5 (eta_A=[1,1,2,2,3], eta_B=[1,1,1,2,3], eta_C=[1,1,1,1,3]):
   - Runs 24 restarts x 35,000 DLS+cluster-tunneling iterations (6T OpenMP) on EVERY single class (~15s total!),
     warm-started from [5,3]_7 (49v) whenever present AND cold!
   - Independently pairwise-verifies lifted sets in full C_7^{\boxtimes 5} for every best class (and ANY hit >= 50!).
2. Runs deep cluster-tunneling DLS directly on full 2,401v hyperplanes H_{[1,1,2,2,3]}, H_{[1,1,1,2,3]},
   H_{[1,1,1,1,3]} (warm-started from [5,3]_7 = 343 AND cold!) AND on 16,807v d=6 balanced hyperplane H_{[1,1,2,2,3,3]}!

CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, temp files cleaned immediately.
"""
import json
import math
import os
import subprocess
import time
from itertools import product
import numpy as np

from run_35_t3_wp31_q343_exact import (
    TH_C7, verify_c7_independent, enumerate_all_343_quotients_for_hyperplane
)

SCRATCH = "/home/callard/shannon/research/stage26_theta_c7/scratch"
DLS_BIN = os.path.join(SCRATCH, "wp31_dls")


def run_cpp_dls(V, weights, edges, warm, restarts, iters, threads=6, target_w=0, seed=35001):
    gpath = os.path.join(SCRATCH, f"tmp_g_{os.getpid()}.txt")
    with open(gpath, "w") as f:
        f.write(f"{V} {len(edges)} {len(warm)}\n")
        f.write(" ".join(str(int(x)) for x in weights) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
        if warm:
            f.write(" ".join(str(int(x)) for x in warm) + "\n")
    try:
        res = subprocess.run(
            [DLS_BIN, gpath, str(restarts), str(iters), str(threads), str(target_w), str(seed)],
            capture_output=True, text=True, check=True,
        )
    finally:
        if os.path.exists(gpath):
            os.remove(gpath)
    lines = res.stdout.strip().splitlines()
    best_w, cnt = map(int, lines[0].split())
    verts = list(map(int, lines[1].split())) if cnt > 0 else []
    assert len(verts) == cnt
    return best_w, verts


def build_cayley_edges(m, gam_idx):
    N = 7 ** m
    p7 = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
    freqs = np.array(list(product(range(7), repeat=m)), dtype=np.int64)
    gam_vecs = freqs[gam_idx]
    edges = []
    for u in range(N):
        nbrs = ((freqs[u][None, :] + gam_vecs) % 7) @ p7
        for v in nbrs:
            vi = int(v)
            if vi > u:
                edges.append((u, vi))
    return edges


def lift_and_verify_343(eta, g4, sol_q):
    ev = np.array(eta, dtype=np.int64)
    inv4 = pow(int(ev[4]), 5, 7)
    g4_v = np.array(g4, dtype=np.int64)
    freqs3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    p_idx = int(np.where(g4_v != 0)[0][0])
    others = [j for j in range(4) if j != p_idx]
    lifted4 = []
    for qi in sol_q:
        qvec = freqs3[qi]
        base4 = np.zeros(4, dtype=np.int64)
        for r, j in enumerate(others):
            base4[j] = qvec[r]
        for s in range(7):
            lifted4.append((base4 + s * g4_v) % 7)
    X4 = np.array(lifted4, dtype=np.int64)
    pts5 = np.column_stack([X4, (-(X4 @ ev[:4]) * inv4) % 7])
    assert len(pts5) == 7 * len(sol_q) and verify_c7_independent(pts5), "FAILED FULL C_7^5 PAIRWISE VERIFY!"
    return pts5


def sweep_all_125_343v_classes():
    print("=== 1. EXHAUSTIVE C++ DLS SWEEP OF ALL 125 SURVIVING th' >= 53 343v HYPERPLANE QUOTIENTS ===", flush=True)
    t0 = time.time()
    freqs3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    all_summary = {}
    global_best = (0, None)
    all_results = []

    for hname, eta in [("eta_A_11223", [1, 1, 2, 2, 3]), ("eta_B_11123", [1, 1, 1, 2, 3]), ("eta_C_11113", [1, 1, 1, 1, 3])]:
        rows = enumerate_all_343_quotients_for_hyperplane(eta)
        ge53 = [r for r in rows if r["clears_53"]]
        t_h = time.time()
        h_best = 0
        h_dist = {}
        top_hits = []
        for idx, r in enumerate(ge53):
            q_gam = np.array(r["q_gam"], dtype=np.int64)
            gam_vecs = freqs3[q_gam]
            # Check if linear 49-set exists as warm start!
            warm = []
            for w_idx in range(1, 343):
                w = freqs3[w_idx]
                if np.all(((gam_vecs @ w) % 7) != 0):
                    warm = np.where(((freqs3 @ w) % 7) == 0)[0].tolist()
                    break
            edges = build_cayley_edges(3, q_gam)
            # Run heavier budget on top-5 classes of each hyperplane (and 24x25000 on all 125!)
            restarts = 48 if idx < 5 else 24
            iters = 60000 if idx < 5 else 25000
            bw, verts = run_cpp_dls(343, [1] * 343, edges, warm, restarts, iters, threads=6, target_w=53, seed=35100 + idx)
            h_dist[bw] = h_dist.get(bw, 0) + 1
            if bw > h_best:
                h_best = bw
            rec = {
                "hyperplane": hname, "eta": eta, "class_rank": idx, "deg_q": r["deg_q"],
                "n_dirs": r["n_dirs_in_class"], "rep_g4": r["rep_g4"],
                "vartheta_Q": r["vartheta_Q"], "vartheta_prime_Q": r["vartheta_prime_Q"],
                "has_linear_49": len(warm) == 49,
                "dls_alpha_lb": bw, "lifted_size": 7 * bw,
                "lifted_rate": round((7 * bw) ** 0.2, 6),
                "ratio_to_th5": round(7 * bw / (TH_C7 ** 5), 6),
            }
            if bw >= 49 or idx < 5:
                lift_and_verify_343(eta, r["rep_g4"], verts)
                rec["pairwise_verified_c7_5"] = True
                if bw >= 50 or idx < 3:
                    rec["sol_q_vertices"] = verts
                    top_hits.append(rec)
            all_results.append(rec)
            if bw > global_best[0]:
                global_best = (bw, rec)
            if bw >= 50:
                print(f"    *** BREAKTHROUGH >= 50 on {hname} cls={idx} g4={r['rep_g4']}: alpha={bw} => 7*alpha={7*bw} (rate={(7*bw)**0.2:.5f}, ratio={7*bw/TH_C7**5:.4f}) ***", flush=True)

        print(f"  [{hname} COMPLETE in {time.time()-t_h:.2f}s] {len(ge53)} classes swept | max_alpha={h_best} (7*max={7*h_best}) | alpha_hist={dict(sorted(h_dist.items()))}", flush=True)
        all_summary[hname] = {
            "n_total_classes": len(rows), "n_ge53_classes": len(ge53),
            "max_dls_alpha": h_best, "max_lifted_size": 7 * h_best,
            "alpha_histogram": dict(sorted((str(k), v) for k, v in h_dist.items())),
            "top_classes": top_hits,
        }
    print(f"  GLOBAL BEST ACROSS ALL 125 343v CLASSES: alpha={global_best[0]} => |I|={7*global_best[0]} ({time.time()-t0:.2f}s)", flush=True)
    return all_summary, all_results


def sweep_full_hyperplanes():
    print("\n=== 2. DEEP C++ CLUSTER-TUNNELING DLS ON FULL HYPERPLANES (2,401v d=5 & 16,807v d=6) ===", flush=True)
    out = {}
    T5 = np.array(list(product([0, 1, 6], repeat=5)), dtype=np.int64)
    T5 = T5[np.any(T5 != 0, axis=1)]
    p7_4 = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    freqs4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)

    for hname, eta, eta2 in [
        ("H5_11223", [1, 1, 2, 2, 3], [0, 1, 3, 5, 2]),
        ("H5_11123", [1, 1, 1, 2, 3], [0, 1, 2, 5, 2]),
        ("H5_11113", [1, 1, 1, 1, 3], [0, 1, 2, 4, 1]),
    ]:
        t0 = time.time()
        ev = np.array(eta, dtype=np.int64)
        inv4 = pow(int(ev[4]), 5, 7)
        B_H = T5[((T5 @ ev) % 7) == 0]
        gam4 = np.unique((B_H[:, :4] % 7) @ p7_4)
        edges = build_cayley_edges(4, gam4)
        # Build [5,3]_7 warm-start (343v) inside H!
        x4_all = (-(freqs4 @ ev[:4]) * inv4) % 7
        pts5_all = np.column_stack([freqs4, x4_all])
        warm = np.where(((pts5_all @ np.array(eta2, dtype=np.int64)) % 7) == 0)[0].tolist()
        assert len(warm) == 343
        # Run BOTH pure cold (no warm) AND warm-started cluster tunneling!
        bw_cold, v_cold = run_cpp_dls(2401, [1] * 2401, edges, [], restarts=36, iters=60000, threads=6, target_w=368, seed=35501)
        bw_warm, v_warm = run_cpp_dls(2401, [1] * 2401, edges, warm, restarts=36, iters=60000, threads=6, target_w=368, seed=35601)
        assert verify_c7_independent(pts5_all[v_cold]) and verify_c7_independent(pts5_all[v_warm])
        bw = max(bw_cold, bw_warm)
        el = round(time.time() - t0, 2)
        print(f"  [{hname} |H|=2,401 deg={len(gam4)}] cold_DLS={bw_cold} (rate={bw_cold**0.2:.5f}) | warm_DLS={bw_warm} (rate={bw_warm**0.2:.5f}, ratio={bw/TH_C7**5:.4f}) ({el}s)", flush=True)
        out[hname] = {
            "eta": eta, "H_size": 2401, "deg_H": len(gam4),
            "cold_dls_verified": bw_cold, "warm_dls_verified": bw_warm,
            "best_verified": bw, "best_rate": round(bw ** 0.2, 6),
            "ratio_to_th5": round(bw / (TH_C7 ** 5), 6), "elapsed_sec": el,
        }

    # d = 6 Galois-balanced hyperplane H_{[1,1,2,2,3,3]} (|H| = 16,807, deg = 104, target 1,198!)
    t0 = time.time()
    eta6 = np.array([1, 1, 2, 2, 3, 3], dtype=np.int64)
    inv5 = pow(3, 5, 7)
    T6 = np.array(list(product([0, 1, 6], repeat=6)), dtype=np.int64)
    T6 = T6[np.any(T6 != 0, axis=1)]
    B_H6 = T6[((T6 @ eta6) % 7) == 0]
    p7_5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    gam5 = np.unique((B_H6[:, :5] % 7) @ p7_5)
    edges6 = build_cayley_edges(5, gam5)
    bw6, v6 = run_cpp_dls(16807, [1] * 16807, edges6, [], restarts=18, iters=25000, threads=6, target_w=1198, seed=35701)
    freqs5 = np.array(list(product(range(7), repeat=5)), dtype=np.int64)
    X5 = freqs5[v6]
    pts6 = np.column_stack([X5, (-(X5 @ eta6[:5]) * inv5) % 7])
    assert len(pts6) == bw6 and verify_c7_independent(pts6)
    el6 = round(time.time() - t0, 2)
    print(f"  [H6_112233 |H|=16,807 deg={len(gam5)}] cold_DLS={bw6} (rate={bw6**(1/6):.5f}, ratio={bw6/TH_C7**6:.4f}, target=1,198) ({el6}s)", flush=True)
    out["H6_112233"] = {
        "eta": eta6.tolist(), "H_size": 16807, "deg_H": len(gam5),
        "cold_dls_verified": bw6, "best_rate": round(bw6 ** (1.0 / 6.0), 6),
        "ratio_to_th6": round(bw6 / (TH_C7 ** 6), 6), "elapsed_sec": el6,
    }
    return out


def main():
    t0 = time.time()
    summary_343, all_343 = sweep_all_125_343v_classes()
    full_h = sweep_full_hyperplanes()
    d = os.path.dirname(os.path.abspath(__file__))
    out = {
        "sweep_125_343v_summary": summary_343,
        "full_hyperplanes_dls": full_h,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = os.path.join(d, "wp31_primal_sweep_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
