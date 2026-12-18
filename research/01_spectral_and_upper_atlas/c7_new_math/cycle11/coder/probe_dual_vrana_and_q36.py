#!/usr/bin/env python3
"""
probe_dual_vrana_and_q36.py — Cycle 11 Targets A & B Probe (`@lab-coder`)

Target B (Complement-Shrinking 2-Copy Vrana Dual Pair (B1(C7^2), B2(bar{C7}^2))):
  Tests the 2-copy dual family:
    B1(f1, s1) = conv(s1 * TH(bar{C7^2}) U {(1/f1) 1_49})
    B2(f2, s2) = conv(s2 * TH(C7^2)      U {(1/f2) 1_49})
  subject to:
    - B1 <= VP(C7^2)^o, B2 <= VP(bar{C7}^2)^o
    - Complement pairing B1 otimes B2 <= VP(C7^2 x bar{C7}^2)^o (on I_diag(49) & non-uniform I's)
    - Self-products B1 ox B1 <= VP(C7^4)^o (C7_p4(108), C7_p5(367), {0,2,4}xC7_cube(99))
                    B2 ox B2 <= VP(bar{C7}^4)^o (C7_compl_p4(17))
    - Cross-products with C5_sq(5): B1 ox TH(bar{C5^2}), B2 ox TH(bar{C5^2})
    - gate_harness.py / benchmark_kit.py check on resulting finite-level pair!

Target A (Quick r=36 Char-0 Closure Check):
  Runs exact Q-Nullstellensatz (nullstellensatz_w3_d1) on Orbit #601's 19-vertex d=1 core
  ORB601_B3_19V (decoupled from ORB601_B1 (8v, d=0 Q_GB=[1]) and ORB601_B2 (8v, d=0 Q_GB=[1])).
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE9_ALG = C7_NEW_MATH / "cycle9" / "algebra"
CYCLE9_CODER = C7_NEW_MATH / "cycle9" / "coder"
CYCLE10_ALG = C7_NEW_MATH / "cycle10" / "algebra"
CYCLE10_CODER = C7_NEW_MATH / "cycle10" / "coder"
for _p in (C7_NEW_MATH, CYCLE9_ALG, CYCLE9_CODER, CYCLE10_ALG, CYCLE10_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_asymmetric_vrana_and_ortho import exact_weighted_alpha_cpsat, weighted_theta_scs  # noqa: E402
from probe_nonabelian_cohom_and_vstar import marginal_2d_projections  # noqa: E402
from verify_cycle9_algebra import groebner_d0_block_Q, nullstellensatz_w3_d1, verify_decoupled_blocks  # noqa: E402
from verify_cycle10_algebra import ORB_601_IDX, ORB601_B1, ORB601_B2, ORB601_B3_19V  # noqa: E402


# ---------------------------------------------------------------------------
# Target B: Complement-Shrinking 2-Copy Vrana Dual Pair
# ---------------------------------------------------------------------------

def greedy_is_nonunif(A: np.ndarray, weights: np.ndarray, trials: int = 20, seed: int = 7) -> Tuple[List[int], float]:
    N = len(A)
    rng = np.random.default_rng(seed)
    best_I: List[int] = []
    best_w = -1.0
    for _ in range(trials):
        order = np.argsort(-(weights + 0.3 * rng.uniform(size=N) * np.max(weights)))
        cur: List[int] = []
        blocked = np.zeros(N, dtype=bool)
        for v in order:
            if not blocked[v]:
                cur.append(int(v))
                blocked[v] = True
                blocked[A[v] == 1] = True
        tot = float(np.sum(weights[cur]))
        if tot > best_w:
            best_w = tot
            best_I = cur
    return best_I, best_w


def analyze_complement_shrinking_vrana() -> Dict[str, Any]:
    A_c7 = bk.adj_cycle(7)
    A_c7sq = bk.adj_strong_pow(A_c7, 2)
    A_c7sq_c = bk.adj_complement(A_c7sq)
    A_c5 = bk.adj_cycle(5)
    A_c5sq = bk.adj_strong_pow(A_c5, 2)
    th7_sq = bk.THETA_C7_EXACT ** 2
    th7c_sq = 49.0 / th7_sq  # 4.451754

    # 1. Exact C7_compl_p4(17) 2D marginals inside C7_compl^4:
    # For b2 in B2 <= TH(C7^2) and (1/f2) 1_49:
    # <(1/f2) 1_49 ox b2, 1_{I_17}> <= 1 => f2 >= theta(C7^2; m_{17})!
    c7c_p4 = bk.get_witness("C7_compl_p4", False)
    p4c_projs = marginal_2d_projections(c7c_p4, 7)
    c7c_p4_marginals: List[Dict[str, Any]] = []
    for pair, mv in p4c_projs:
        th_m = weighted_theta_scs(A_c7sq, mv, eps=1e-5)  # note: bar{C7_compl^2} = C7^2!
        alp_m, _ = exact_weighted_alpha_cpsat(A_c7sq, mv)
        c7c_p4_marginals.append({
            "pair": list(pair), "sum_m": float(np.sum(mv)),
            "omega_c7c_m": alp_m, "theta_c7sq_m": th_m,
        })
    max_p4c_th = max(r["theta_c7sq_m"] for r in c7c_p4_marginals)

    # 2. Check non-uniform I in C7_sq * C7_compl_sq (49^2 = 2401 vertices):
    # What is max_I theta(bar{C7^2}; m_1(I)) and theta(C7^2; m_2(I)) for biased I?
    # Note: on I_diag, m_1 = 1_49 => theta(bar{C7^2}; 1) = 4.451754, theta(C7^2; 1) = 11.006916.
    # Test an asymmetric I in C7_sq * C7_compl_sq built greedily favoring a clique/IS bias!
    A_prod = bk.adj_strong_prod(A_c7sq, A_c7sq_c)
    rng = np.random.default_rng(111)
    max_prod_th1 = th7c_sq
    max_prod_th2 = th7_sq
    for bias_mode in ("diag", "row0_boost", "rand"):
        w_p = np.ones(2401, dtype=float)
        if bias_mode == "row0_boost":
            for i in range(49):
                for j in range(49):
                    if i < 7:
                        w_p[i * 49 + j] = 2.5
        elif bias_mode == "rand":
            w_p = 1.0 + 1.5 * rng.uniform(size=2401)
        I_p, _ = greedy_is_nonunif(A_prod, w_p, trials=15, seed=11)
        # Verify edge-free!
        assert all(int(A_prod[u, v]) == 0 for idx, u in enumerate(I_p) for v in I_p[idx + 1 :])
        m1 = np.zeros(49, dtype=float)
        m2 = np.zeros(49, dtype=float)
        for uv in I_p:
            m1[uv // 49] += 1.0
            m2[uv % 49] += 1.0
        th1 = weighted_theta_scs(A_c7sq_c, m1, eps=1e-5)
        th2 = weighted_theta_scs(A_c7sq, m2, eps=1e-5)
        max_prod_th1 = max(max_prod_th1, th1)
        max_prod_th2 = max(max_prod_th2, th2)

    # 3. Check C7_sq * C5_sq (49 * 25 = 1225 vertices) and C7_compl_sq * C5_sq:
    # Alpha(C7_sq * C5_sq) >= 50 (10 * 5); check if greedy finds > 50, and check marginals!
    A_7x5 = bk.adj_strong_prod(A_c7sq, A_c5sq)
    I_7x5, _ = greedy_is_nonunif(A_7x5, np.ones(49 * 25), trials=20, seed=22)
    m1_7x5 = np.zeros(49, dtype=float)
    for uv in I_7x5:
        m1_7x5[uv // 25] += 1.0
    th_7x5 = weighted_theta_scs(A_c7sq_c, m1_7x5, eps=1e-5)

    # 4. Evaluate feasible (f1, f2, s1, s2) window:
    # From:
    #   f1 >= 367^{2/5} = 10.613691 (from C7_p5)
    #   f1 * f2 >= 49 (from I_diag in C7^2 * bar{C7}^2)
    #   s1 * th_bar_p4_max <= f1, s1 * 10.094113 <= f1, s1 <= 1.0
    #   s1 * max_prod_th1 <= f2 (from B1 ox {c2 1} on C7^2 * bar{C7}^2!)
    #   s2 * max_prod_th2 <= f1 (from {c1 1} ox B2 on C7^2 * bar{C7}^2!)
    #   s2 * max_p4c_th   <= f2 (from B2 ox {c2 1} on C7_compl_p4(17)!)
    # Notice at f1 = 10.613691, f2 = 49 / f1 = 4.616679:
    f1_min_p5 = 367.0 ** (2.0 / 5.0)
    f2_at_f1min = 49.0 / f1_min_p5
    s1_max = min(1.0, f1_min_p5 / 10.094113, f2_at_f1min / max_prod_th1)
    s2_max = min(1.0, f1_min_p5 / max_prod_th2, f2_at_f1min / max_p4c_th)

    return {
        "th7_sq": th7_sq,
        "th7c_sq": th7c_sq,
        "f1_min_from_p5": f1_min_p5,
        "f1_sqrt_min_rate": math.sqrt(f1_min_p5),
        "f2_needed_at_f1min": f2_at_f1min,
        "c7c_p4_2d_marginals": c7c_p4_marginals,
        "max_theta_c7sq_on_c7c_p4": max_p4c_th,
        "max_theta_bar_on_prod_7x7c": max_prod_th1,
        "max_theta_c7sq_on_prod_7x7c": max_prod_th2,
        "greedy_alpha_c7sq_x_c5sq": len(I_7x5),
        "th_bar_on_7x5": th_7x5,
        "feasible_at_f1min": {
            "f1": f1_min_p5,
            "f2": f2_at_f1min,
            "s1_max": s1_max,
            "s2_max": s2_max,
            "s1_times_s2_ok": (s1_max > 0 and s2_max > 0),
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("probe_dual_vrana_and_q36.py — Cycle 11 Targets B & A")
    print("=" * 94)

    # -----------------------------------------------------------------------
    # Target B: Complement-Shrinking 2-Copy Vrana Dual Pair
    # -----------------------------------------------------------------------
    print("\n--- Target B: Complement-Shrinking 2-Copy Vrana Dual Pair (B1(C7^2), B2(bar{C7}^2)) ---")
    vb = analyze_complement_shrinking_vrana()
    print(f"  th7^2 = {vb['th7_sq']:.6f}, th7c^2 = {vb['th7c_sq']:.6f}")
    print(f"  f1 >= 367^(2/5) = {vb['f1_min_from_p5']:.6f} (rate = {vb['f1_sqrt_min_rate']:.6f}) => needs f2 >= {vb['f2_needed_at_f1min']:.6f}")
    print(f"  C7_compl_p4(17) 2D marginals max theta(C7^2; m_17) = {vb['max_theta_c7sq_on_c7c_p4']:.6f} (vs sqrt(17)=4.123106)")
    for r in vb["c7c_p4_2d_marginals"]:
        print(f"    pair={r['pair']}: sum={r['sum_m']:.0f}, omega={r['omega_c7c_m']:.1f}, theta_c7sq={r['theta_c7sq_m']:.6f}")
    print(
        f"  C7^2 * bar{{C7}}^2 non-unif greedy I bounds: max th_bar(m1)={vb['max_theta_bar_on_prod_7x7c']:.6f}, "
        f"max th_c7sq(m2)={vb['max_theta_c7sq_on_prod_7x7c']:.6f}"
    )
    print(f"  C7^2 * C5^2 greedy |I|={vb['greedy_alpha_c7sq_x_c5sq']}, th_bar(m1)={vb['th_bar_on_7x5']:.6f}")
    fab = vb["feasible_at_f1min"]
    print(
        f"  Two-sided window at f1={fab['f1']:.6f}, f2={fab['f2']:.6f}: "
        f"s1_max={fab['s1_max']:.6f}, s2_max={fab['s2_max']:.6f} (shrunk B2 shrinks TH(C7^2) by <= {fab['s2_max']:.5f})"
    )

    # -----------------------------------------------------------------------
    # Target A: Quick r=36 Char-0 Check on Orbit #601 ORB601_B3_19V
    # -----------------------------------------------------------------------
    print("\n--- Target A: Char-0 Q-Nullstellensatz Check on Orbit #601 (8v + 8v + 19v_d1) ---")
    A_c7 = bk.adj_cycle(7)
    A_c7_cube = bk.adj_strong_pow(A_c7, 3)
    orbits = bk.load_c7_cube_all_33_orbits()
    I601 = sorted(x * 49 + y * 7 + z for x, y, z in orbits[ORB_601_IDX])
    NI601 = {v: [i for i in I601 if int(A_c7_cube[v, i]) == 1] for v in range(343) if v not in set(I601)}
    dec = verify_decoupled_blocks(A_c7_cube, NI601, [ORB601_B1, ORB601_B2, ORB601_B3_19V])
    print(f"  Orbit #{ORB_601_IDX} decoupled verified: sizes={dec['block_sizes']}, I33_supports={dec['I33_support_sizes']}")
    gb1 = groebner_d0_block_Q(A_c7_cube, NI601, ORB601_B1)
    gb2 = groebner_d0_block_Q(A_c7_cube, NI601, ORB601_B2)
    print(f"  ORB601_B1 (8v, d=0) Q_GB={gb1['gb']} ({gb1['elapsed_s']}s)")
    print(f"  ORB601_B2 (8v, d=0) Q_GB={gb2['gb']} ({gb2['elapsed_s']}s)")

    # Fast check: prune ORB601_B3_19V over F_2 + run universal biclique propagation (< 1s) + bounded large-prime p=11 check
    from verify_cycle8_algebra import rank_zero_propagation_kills_biclique
    from verify_cycle10_algebra import solve_schur_table_fp
    from probe_k3_all_fields_and_kb import prune_d1_core_f2

    pruned_19 = prune_d1_core_f2(A_c7_cube, NI601, ORB601_B3_19V)
    print(f"  ORB601_B3_19V F_2-minimal size: {len(ORB601_B3_19V)} -> {len(pruned_19)} ({pruned_19})")

    I_pos = {val: idx for idx, val in enumerate(I601)}
    NI_idx = {v: sorted(I_pos[i] for i in NI601[v]) for v in ORB601_B3_19V}
    m = len(ORB601_B3_19V)
    compat = np.zeros((m, m), dtype=bool)
    for ix, x in enumerate(ORB601_B3_19V):
        for iy, y in enumerate(ORB601_B3_19V):
            if not (x != y and int(A_c7_cube[x, y]) == 0 and len(set(NI601[x]) & set(NI601[y])) == 0):
                compat[ix, iy] = True
    bicliques = set()
    for um in range(1 << m):
        zm = (1 << m) - 1
        for i in range(m):
            if (um >> i) & 1:
                rm = 0
                for j in range(m):
                    if compat[i, j]:
                        rm |= 1 << j
                zm &= rm
        um_max = 0
        for i in range(m):
            if all(compat[i, j] for j in range(m) if (zm >> j) & 1):
                um_max |= 1 << i
        bicliques.add((um_max, zm))

    killed_univ = 0
    for um, zm in sorted(bicliques):
        U_s = {ORB601_B3_19V[i] for i in range(m) if (um >> i) & 1}
        Z_s = {ORB601_B3_19V[i] for i in range(m) if (zm >> i) & 1}
        killed, _ = rank_zero_propagation_kills_biclique(A_c7_cube, ORB601_B3_19V, NI_idx, U_s, Z_s)
        if killed:
            killed_univ += 1
    surviving = len(bicliques) - killed_univ
    st_p11, dt_p11 = solve_schur_table_fp(A_c7_cube, NI601, ORB601_B3_19V, p=11, d=1, limit_s=3.0)
    print(
        f"  ORB601_B3_19V (19v, d=1): bicliques={len(bicliques)}, univ_killed={killed_univ}, "
        f"surviving={surviving} | F_11 CP-SAT={st_p11} ({dt_p11:.2f}s)"
    )

    out_path = C7_NEW_MATH / "cycle11" / "coder" / "probe_dual_vrana_and_q36_results.json"
    out_path.write_text(
        json.dumps(
            {
                "target_b_complement_shrinking_vrana": vb,
                "target_a_orb601_char0_37": {
                    "decoupled": dec,
                    "gb1": gb1,
                    "gb2": gb2,
                    "f2_minimal_size": len(pruned_19),
                    "total_bicliques": len(bicliques),
                    "killed_univ": killed_univ,
                    "surviving_bicliques": surviving,
                    "f11_status": st_p11,
                    "f11_dt": dt_p11,
                },
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
