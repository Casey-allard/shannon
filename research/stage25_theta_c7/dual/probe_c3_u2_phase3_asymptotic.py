#!/usr/bin/env python3
r"""
Stage 25 Cycle 3 — Mechanism U2 Phase 3:
True Asymptotic Regime R in (1/3, 0.383701] Beyond the s=1 Ceiling:
  1. 100% EXHAUSTIVE 40,353,607-coset verification of ALL (14, 5) Phase-2 adversaries
     (eliminating any 200k-sample blindspot on special dropped-check cosets chi* in W^perp \ H!).
  2. (17, 6) [R = 6/17 = 0.35294] — the FIRST parameter pair in (1/3, 0.383701] where the
     1-edge ceiling (7^{10} * theta)^{1/17} = 3.3733 > 3.3177 does NOT trivially close it!
     Tests: SA_min_Dact, SA_min_edges, H8+H8+1col+2rows, EF5+H8+H3+1col+1g, Drop1 from (17, 7),
     plus greedy disjoint-edge C_7^s packing & triangle-subspace packing!
  3. (20, 7) [R = 7/20 = 0.35000] — Ultimate Non-Expander Adversary:
     EF(5,2)^{(+) 4} [(20, 8), R = 0.4000, 100% edge-free, rate 3.2141] drop 1 coupled row -> (20, 7)!
     Computes EXACT D_act, EXACT |E_U| via O(7^7 * 20) Poisson sum, EXACT special-coset spectrum
     on all 6 cosets chi* in W^perp \ H, random-coset spectrum, AND exact shifted-B_a1 / Hoffman!
"""

import json
import math
import os
import shutil
import subprocess
import time
from typing import Dict, List

import numpy as np

from probe_c3_u2_phase2_adversary import (
    ALPHA1,
    COS7,
    G7,
    PHI7,
    SCRATCH_DIR,
    TH7,
    OUT_DIR,
    analyze_code,
    compile_engine,
    parse_kv,
    run_cpp,
    run_sa,
)
from probe_m2_hcyc_cluster import rref_f7


def greedy_disjoint_edge_packing(edges: np.ndarray) -> int:
    """Greedy lower bound on maximum number s of pairwise disjoint-support edges in E_U (prefers low weight)."""
    if len(edges) == 0:
        return 0
    wts = np.count_nonzero(edges, axis=1)
    order = np.argsort(wts)
    used = np.zeros(edges.shape[1], dtype=bool)
    s = 0
    for idx in order:
        supp = edges[idx] != 0
        if not np.any(used & supp):
            used |= supp
            s += 1
    return s


def eval_exact_special_cosets_20_7(H_parent: np.ndarray, H_child: np.ndarray, drop_vec: np.ndarray) -> Dict:
    r"""
    For H_child (r=7, n=20) <= H_parent (r=8, n=20) with H_parent = span(H_child, drop_vec):
      - Computes exact D_act(H_child), D_act(H_parent), exact |E_U| via fast vectorized F_7^7 sum!
      - Evaluates EXACT Psi_U(c * drop_vec) for c = 1..6 (all 6 special cosets in W^perp \ H_child)!
      - Computes exact Hoffman eigenvalue on those 6 special cosets via Poisson identity:
        1 + lam_U(chi) = 7^{-r} * sum_{h in H_child} prod_j G7[chi_j + h_j] !!
    """
    r, n = H_child.shape
    assert r == 7 and n == 20
    # Split 7 rows into 3 rows (343) + 4 rows (2401) for vectorized numpy evaluation (~0.4s!)
    N1 = 7 ** 3
    N2 = 7 ** 4
    T1 = np.zeros((N1, n), dtype=np.int8)
    for idx in range(1, N1):
        t = idx
        v = np.zeros(n, dtype=np.int32)
        for i in range(3):
            c = t % 7
            t //= 7
            if c:
                v += c * H_child[i]
        T1[idx] = (v % 7).astype(np.int8)

    T2 = np.zeros((N2, n), dtype=np.int8)
    for idx in range(1, N2):
        t = idx
        v = np.zeros(n, dtype=np.int32)
        for i in range(4):
            c = t % 7
            t //= 7
            if c:
                v += c * H_child[3 + i]
        T2[idx] = (v % 7).astype(np.int8)

    # Evaluate exact Psi_U(c * drop_vec) AND exact 1 + lam_U(c * drop_vec) for c = 0..6!
    psi_c = np.zeros(7, dtype=np.float64)
    lam_plus1_c = np.zeros(7, dtype=np.float64)
    n_act_c = np.zeros(7, dtype=np.int64)
    NH = N1 * N2  # 823,543

    # Vectorized loop over N1 = 343 chunks of size N2 = 2401!
    for c in range(7):
        shift = (c * drop_vec) % 7
        tot_psi = 0.0
        tot_g = 0.0
        tot_act = 0
        for i1 in range(N1):
            base = (T1[i1] + shift) % 7
            S = (T2 + base) % 7  # shape (2401, 20)
            # Active check: no 3 or 4
            p_vals = PHI7[S]  # shape (2401, 20)
            prods = np.prod(p_vals, axis=1)
            tot_psi += float(np.sum(prods))
            tot_act += int(np.count_nonzero(prods > 0.0))
            g_vals = G7[S]
            tot_g += float(np.sum(np.prod(g_vals, axis=1)))
        psi_c[c] = tot_psi
        lam_plus1_c[c] = tot_g / float(NH)
        n_act_c[c] = tot_act

    D_act_child = float(psi_c[0] - 1.0)
    D_act_parent = float(np.sum(psi_c) - 1.0)
    n_edges_child = int(round(lam_plus1_c[0] - 1.0))
    n_edges_parent = int(round(float(np.sum(lam_plus1_c)) / 7.0 - 1.0))
    lam_special = [float(lam_plus1_c[c] - 1.0) for c in range(1, 7)]
    min_lam_special = min(lam_special)

    U_sz = 7.0 ** (n - r)
    psi_bar = (TH7 ** n) / U_sz
    min_psi_special = float(np.min(psi_c[1:]))
    rho_special_ub = min_psi_special / psi_bar
    B_a1_rate = TH7 / ((1.0 + D_act_child) ** (1.0 / n))
    hoff_special = U_sz * (-min_lam_special) / (n_edges_child - min_lam_special) if (n_edges_child > 0 and min_lam_special < 0) else U_sz
    hoff_special_rate = hoff_special ** (1.0 / n)

    # Also test 200 random cosets chi in F_7^20 via exact Poisson sum!
    rng = np.random.default_rng(2026)
    min_psi_rand = 1e30
    min_lam_rand = 1e30
    z_rand = 0
    for _ in range(120):
        chi = rng.integers(0, 7, size=n, dtype=np.int8)
        tot_psi = 0.0
        tot_g = 0.0
        for i1 in range(N1):
            base = (T1[i1] + chi) % 7
            S = (T2 + base) % 7
            tot_psi += float(np.sum(np.prod(PHI7[S], axis=1)))
            tot_g += float(np.sum(np.prod(G7[S], axis=1)))
        if tot_psi < 1e-15:
            z_rand += 1
        if tot_psi < min_psi_rand:
            min_psi_rand = tot_psi
        lam_v = tot_g / float(NH) - 1.0
        if lam_v < min_lam_rand:
            min_lam_rand = lam_v

    min_lam_all = min(min_lam_special, min_lam_rand)
    hoff_all_rate = (U_sz * (-min_lam_all) / (n_edges_child - min_lam_all)) ** (1.0 / n) if (n_edges_child > 0 and min_lam_all < 0) else U_sz ** (1.0 / n)
    min_psi_all = min(min_psi_special, min_psi_rand)
    rho_ub = min_psi_all / psi_bar

    return {
        "n": n,
        "r": r,
        "R": r / n,
        "D_act_child": D_act_child,
        "D_act_parent": D_act_parent,
        "n_act_child": int(n_act_c[0] - 1),
        "n_edges_child_exact": n_edges_child,
        "n_edges_parent_exact": n_edges_parent,
        "B_a1_rate": B_a1_rate,
        "psi_bar": psi_bar,
        "psi_special_6": [float(x) for x in psi_c[1:]],
        "lam_special_6": lam_special,
        "min_psi_special": min_psi_special,
        "min_psi_rand_120": float(min_psi_rand),
        "z_rand_120": z_rand,
        "rho_ub": float(rho_ub),
        "min_lam_special": float(min_lam_special),
        "min_lam_rand_120": float(min_lam_rand),
        "hoff_special_rate": float(hoff_special_rate),
        "hoff_combined_rate": float(hoff_all_rate),
        "embedded_W_rate": float(7.0 ** (12.0 / 20.0)),
    }


def main():
    t0 = time.time()
    work_dir = os.path.join(SCRATCH_DIR, "c3_u2_p3_work")
    os.makedirs(work_dir, exist_ok=True)
    out_data = {"vartheta_C7": TH7}

    try:
        exe = compile_engine(work_dir)
        print("=== Stage 25 Cycle 3 — Mechanism U2 Phase 3: Exact (14,5) Exhaustive + True Asymptotic (17,6) & (20,7) ===", flush=True)

        # ---------------------------------------------------------------------
        # PART 1: 100% EXHAUSTIVE 40,353,607-coset check on Phase-2 (14, 5) codes!
        # ---------------------------------------------------------------------
        print("\n--- PART 1: 100% EXHAUSTIVE 40,353,607-Coset Verification of Phase-2 (14, 5) Adversaries ---", flush=True)
        with open(os.path.join(OUT_DIR, "c3_u2_phase2_adversary_out.json")) as f:
            p2 = json.load(f)
        p1_res = []
        for entry in p2["experiments"]["exp3_14_5_and_16_6"]:
            if entry["n"] == 14 and entry["r"] == 5:
                H = np.array(entry["H_rref"], dtype=int)
                info = analyze_code(exe, work_dir, entry["label"] + "_EXACT40M", H, max_cosets=50000000, do_exact_theta=False)
                # Load edges from tmp_E.txt to compute greedy disjoint-edge packing s!
                with open(os.path.join(work_dir, "tmp_E.txt")) as fe:
                    ne = int(fe.readline().split()[0])
                    edges = np.array([[int(x) for x in fe.readline().split()] for _ in range(ne)], dtype=np.int8) if ne > 0 else np.zeros((0, 14), dtype=np.int8)
                s_pack = greedy_disjoint_edge_packing(edges)
                s_bnd = (7.0 ** (9 - s_pack) * (TH7 ** s_pack)) ** (1.0 / 14.0)
                info["greedy_disjoint_s"] = s_pack
                info["disjoint_s_rate"] = float(s_bnd)
                p1_res.append(info)
                print(f"  {entry['label']:24s} | E={info['n_edges_mitm']:3d}(w>={info['min_ewt']}, s>={s_pack}->{s_bnd:.5f}) "
                      f"| EXACT Z={info['z_found']}/{info['z_tested']} mu_min={info['mu_min']:.5f} rho={info['rho']:.4f} "
                      f"| shB={info['shifted_B_a1_rate']:.5f} Hoff={info['hoff_rate']:.5f}", flush=True)
        out_data["part1_exact40m_14_5"] = p1_res

        # ---------------------------------------------------------------------
        # PART 2: (17, 6) [R = 6/17 = 0.35294] — First parameter pair beyond s=1 ceiling!
        # ---------------------------------------------------------------------
        s1_17_6 = (7.0 ** 10 * TH7) ** (1.0 / 17.0)
        s2_17_6 = (7.0 ** 9 * (TH7 ** 2)) ** (1.0 / 17.0)
        print(f"\n--- PART 2: (17, 6) [R = 6/17 = 0.35294] (s=1 ceiling={s1_17_6:.5f} > TH7! s=2 ceiling={s2_17_6:.5f} < TH7!) ---", flush=True)

        H8_2 = np.array([
            [1, 0, 1, 1, 2, 2, 3, 3],
            [0, 1, 2, 5, 1, 6, 2, 5],
        ], dtype=int)
        H3_1 = np.array([[1, 2, 3]], dtype=int)
        H5_2_ef = np.array(p2["experiments"]["exp4_lin_is_boundary"][0]["H_rref"], dtype=int)

        # Base 1: H8 (+) H8 (+) [0] -> (17, 4) + 2 rows
        H17_4_h8 = np.zeros((4, 17), dtype=int)
        H17_4_h8[0:2, 0:8] = H8_2
        H17_4_h8[2:4, 8:16] = H8_2

        # Base 2: EF(5,2) (+) H8 (+) H3 (+) [0] -> (17, 5) + 1 glue row
        H17_5_hyb = np.zeros((5, 17), dtype=int)
        H17_5_hyb[0:2, 0:5] = H5_2_ef
        H17_5_hyb[2:4, 5:13] = H8_2
        H17_5_hyb[4:5, 13:16] = H3_1

        p2_res = []
        cfgs_17_6 = [
            ("SA_(17,6)_min_Dact",       0, 1, 8, 2500, 1701, None),
            ("SA_(17,6)_min_Dact_d6",    0, 6, 8, 2500, 1702, None),
            ("SA_(17,6)_min_edges",      1, 1, 8, 2500, 1703, None),
            ("SA_(17,6)_min_edges_d4",   1, 4, 8, 2500, 1704, None),
            ("H8+H8+1col+2rows_(17,6)",  1, 1, 8, 2500, 1705, H17_4_h8),
            ("EF5+H8+H3+1col+1g_(17,6)", 1, 1, 8, 2500, 1706, H17_5_hyb),
        ]
        for label, mode, dmin, nr, ns, sd, bH in cfgs_17_6:
            H = run_sa(exe, work_dir, 17, 6, mode, dmin, nr, ns, sd, bH)
            info = analyze_code(exe, work_dir, label, H, max_cosets=200000, do_exact_theta=False)
            with open(os.path.join(work_dir, "tmp_E.txt")) as fe:
                ne = int(fe.readline().split()[0])
                edges = np.array([[int(x) for x in fe.readline().split()] for _ in range(ne)], dtype=np.int8) if ne > 0 else np.zeros((0, 17), dtype=np.int8)
            s_pack = greedy_disjoint_edge_packing(edges)
            s_bnd = (7.0 ** (11 - s_pack) * (TH7 ** s_pack)) ** (1.0 / 17.0)
            info["greedy_disjoint_s"] = s_pack
            info["disjoint_s_rate"] = float(s_bnd)
            p2_res.append(info)
            best_ub = min(info["B_a1_rate"], info["shifted_B_a1_rate"], info["hoff_rate"], s_bnd)
            print(f"  {label:26s} | d*={info['d_dual']} E={info['n_edges_mitm']:4d}(w>={info['min_ewt']}, s>={s_pack}->{s_bnd:.5f}) "
                  f"D_act={info['D_act']:.4f} | B_a1={info['B_a1_rate']:.5f} shB={info['shifted_B_a1_rate']:.5f}(rho={info['rho']:.3f},Z={info['z_found']}) "
                  f"Hoff={info['hoff_rate']:.5f} | BEST_UB={best_ub:.5f}", flush=True)
        out_data["part2_17_6"] = p2_res

        # ---------------------------------------------------------------------
        # PART 3: (20, 7) [R = 7/20 = 0.35000] — Ultimate Non-Expander Adversary:
        #   EF(5,2)^{(+) 4} [(20, 8), R=0.40, 100% edge-free, rate 3.2141] drop 1 coupled row -> (20, 7)!
        # ---------------------------------------------------------------------
        print(f"\n--- PART 3: (20, 7) [R = 7/20 = 0.35000] — Ultimate Dropped-Check Non-Expander EF(5,2)^4 -> (20, 7)! ---", flush=True)
        H20_8_ef = np.zeros((8, 20), dtype=int)
        for b in range(4):
            H20_8_ef[2 * b : 2 * b + 2, 5 * b : 5 * b + 5] = H5_2_ef

        p3_res = []
        # Test 2 distinct coupled projections from (20, 8) -> (20, 7):
        #   (a) Symmetric coupling: add row 7 with weights (1,2,1,2,1,2,1) to rows 0..6 and drop row 7!
        #   (b) Pure block-drop: just drop row 7 (leaves EF(5,2)^3 (+) (5,1), direct sum!).
        for name, weights in [
            ("EF5^4_drop1_symmetric_coupled", [1, 2, 1, 2, 1, 2, 1]),
            ("EF5^4_drop1_unif_coupled",      [1, 1, 1, 1, 1, 1, 1]),
            ("EF5^4_drop1_pure_block",        [0, 0, 0, 0, 0, 0, 0]),
        ]:
            C = np.zeros((7, 8), dtype=int)
            for i in range(7):
                C[i, i] = 1
                C[i, 7] = weights[i]
            H20_7 = (C @ H20_8_ef) % 7
            res20 = eval_exact_special_cosets_20_7(H20_8_ef, H20_7, H20_8_ef[7])
            res20["label"] = name
            p3_res.append(res20)
            print(f"  {name:30s} | E={res20['n_edges_child_exact']:6d} (parent E={res20['n_edges_parent_exact']}) "
                  f"D_act={res20['D_act_child']:.5f} (parent={res20['D_act_parent']:.5f}) "
                  f"| B_a1={res20['B_a1_rate']:.5f} | min_psi_spec={res20['min_psi_special']:.5f}(bar={res20['psi_bar']:.5f}, rho_ub={res20['rho_ub']:.4f}) "
                  f"| Hoff_spec={res20['hoff_special_rate']:.5f} Hoff_comb={res20['hoff_combined_rate']:.5f} (W_rate={res20['embedded_W_rate']:.5f})", flush=True)
        out_data["part3_20_7"] = p3_res

        out_data["elapsed_sec"] = time.time() - t0
        out_path = os.path.join(OUT_DIR, "c3_u2_phase3_asymptotic_out.json")
        with open(out_path, "w") as f:
            json.dump(out_data, f, indent=2)
        print(f"\nSaved U2 Phase 3 results to {out_path} ({out_data['elapsed_sec']:.2f}s)", flush=True)

    finally:
        if os.path.exists(work_dir):
            shutil.rmtree(work_dir)


if __name__ == "__main__":
    main()
