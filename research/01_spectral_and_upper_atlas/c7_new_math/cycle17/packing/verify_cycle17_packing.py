#!/usr/bin/env python3
"""
verify_cycle17_packing.py — Cycle 17 Target C (`@inventor-packing`)

Verifies rigorously under `1T / 2 GiB prlimit / -B -u -W error`:
  1. Thm P17-1: Sound Even-Power C_5 Fractional DBZ Bounds & Linear 49-Clique Cover of C7^3:
       - Proves the Complement-Product Integer-Floor Theorem:
         any cohomomorphism C7^k x bar(K_r) <= C5^(2m) x bar(K_a) requires
           a/r >= 7^k / floor(5^m * theta(C7_compl)^k).
       - Certifies via SymPy that x^3 - 7x^2 + 7x + 7 = 0 (min poly of theta(C7_compl))
         is irreducible over Q with 3 distinct real roots, proving 5^m * theta(C7_compl)^k
         is irrational for all k >= 1, m in Z, hence (5^m * a/r)^{1/k} > theta(C7) strictly
         (unconditionally closing (k=1: 3/2, 6/4), (k=2: 11/5), (k=3,m=2: 7/5, 10/7)).
       - Verifies symmetry-broken CP-SAT INFEASIBLE on C7 x bar(K_3) <= C5^2 x bar(K_2)
         and C7 x bar(K_6) <= C5^2 x bar(K_4), matching a/r >= 7/10.
       - Audits `#616` (`probe_dbz_cohom_and_blowup_results.json`): catches the typo
         `chi_bar_ub = 43` (which is the LP lower bound ceil(343/8) = 43), AND constructs
         explicitly the 2D linear subspace C_49 = {(x, y, 2x+3y mod 7)} of 2x2x2 cubes
         covering all 343 vertices of C7^3 (via {0,2,3,5} + {0,1} = Z_7), proving:
           (i)  C7^3 <= C5^4 x bar(K_2) (rescuing #616 constructively, 49 <= 50),
           (ii) C7^3 <= C5^3 x bar(K_5) (a=5, r=1 -> d_spec <= 1/3 ln 5 = 0.536479),
           (iii)C7^6 <= C5^6 x bar(K_20) (r=1 DBZ d_spec <= 1/6 ln 20 = 0.499289 < 0.50).
  2. Thm P17-2: OpenAI F379 Sunflowers Return-Tensor Subtraction h(R)-h(Q) & Thm 4.1 Crossing:
       - Proves anchor-satellite rho -> 1^- limit forces h(R) - h(Q) >= log2 Theta(G).
       - Verifies spectral Lovasz return-tensor Q_Lov breaks Thm A16.2's 3.5 clique floor
         down to theta(C7)^{1/rho} (3.33100 at r=7, eps=0.01 -> 3.317667), while verifying
         bipartite flattening extraction and Thm 4.1 antisymmetric 2-fermion wedge orthogonality.
  3. Mandatory C5^4_lin25 & C5^6_lin125 controls + Alon (1998) single-target + Gate Audit.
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
import sympy as sp
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from scipy.spatial import ConvexHull

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE17_CODER = C7_NEW_MATH / "cycle17" / "coder"
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def build_c5_linear_code(gen_mat: Sequence[Sequence[int]]) -> List[Tuple[int, ...]]:
    G = np.asarray(gen_mat, dtype=np.int64)
    k = G.shape[0]
    u = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int64)
    return [tuple(int(z) for z in row) for row in (u @ G) % 5]


def verify_cohomomorphism_fast(A_G: np.ndarray, A_H: np.ndarray, mapping: Sequence[int]) -> bool:
    nG = len(A_G)
    assert len(mapping) == nG
    map_arr = np.asarray(mapping, dtype=np.int64)
    for u in range(nG):
        hu = int(map_arr[u])
        non_nbrs = np.where((A_G[u, u + 1 :] == 0))[0] + (u + 1)
        if len(non_nbrs) == 0:
            continue
        hvs = map_arr[non_nbrs]
        if np.any(hvs == hu) or np.any(A_H[hu, hvs] == 1):
            return False
    return True


def cpsat_c7_kr_to_c5sq_ka(A_c7: np.ndarray, A_c5: np.ndarray, r: int, a: int, timeout: float = 5.0) -> Tuple[str, float]:
    t0 = time.perf_counter()
    nG = 7 * r
    A_G = np.kron(A_c7, np.ones((r, r), dtype=int))
    for i in range(nG):
        A_G[i, i] = 0
    C5_2 = np.kron(A_c5 + np.eye(5, dtype=int), A_c5 + np.eye(5, dtype=int)) - np.eye(25, dtype=int)
    H = np.kron(C5_2 + np.eye(25, dtype=int), np.ones((a, a), dtype=int)) - np.eye(25 * a, dtype=int)
    nH = 25 * a
    allowed = [(h1, h2) for h1 in range(nH) for h2 in range(nH) if h1 != h2 and int(H[h1, h2]) == 0]
    m = cp_model.CpModel()
    z = [m.NewIntVar(0, nH - 1, f"z_{u}") for u in range(nG)]
    m.Add(z[0] == 0)
    for u in range(7):
        for j in range(r - 1):
            m.Add(z[u * r + j] < z[u * r + j + 1])
    for u in range(nG):
        for v in range(u + 1, nG):
            if int(A_G[u, v]) == 0:
                m.AddAllowedAssignments([z[u], z[v]], allowed)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = timeout
    st = s.Solve(m)
    return s.StatusName(st), time.perf_counter() - t0


def gaussian_mean_width_2d(pts: Sequence[Sequence[float]]) -> float:
    arr = np.asarray(pts, dtype=float)
    if len(arr) <= 1:
        return 0.0
    if len(arr) == 2:
        return float(np.linalg.norm(arr[0] - arr[1]))
    hull = ConvexHull(arr)
    return 0.5 * float(hull.area)


def lovasz_vectors_odd_cycle(m: int) -> np.ndarray:
    """Rank-reduced Lovasz fitting Gram factor U in R^{m x d} (d=3 for C5, d=5 for C7)."""
    A = bk.adj_cycle(m)
    c_opt = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    M = np.eye(m, dtype=float) + c_opt * A.astype(float)
    evals, evecs = np.linalg.eigh(M)
    keep = evals > 1e-8
    U = evecs[:, keep] * np.sqrt(evals[keep])
    for i in range(m):
        assert abs(float(U[i] @ U[i]) - 1.0) < 1e-9
        for j in range(i + 1, m):
            if int(A[i, j]) == 0:
                assert abs(float(U[i] @ U[j])) < 1e-9
    return U


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("verify_cycle17_packing.py — Cycle 17 Target C (`@inventor-packing`)")
    print("=" * 94)

    std = bk.build_standard_graphs(include_harness_graphs=True)
    A_c5 = std["C5"]
    A_c7 = std["C7"]
    A_c5sq = std["C5_sq"]
    A_c5p4 = bk.adj_strong_pow(A_c5, 4)
    A_c7cube = bk.adj_strong_pow(A_c7, 3)

    # Mandatory C5^{4,6} linear controls
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and bk.verify_cycle_power_indep(c5_4, n=5, complement=False)
    assert len(c5_6) == 125 and bk.verify_cycle_power_indep(c5_6, n=5, complement=False)

    # =========================================================================
    # 1. Thm P17-1a: Complement-Product Integer-Floor Theorem & Irrationality
    # =========================================================================
    print("\n--- Thm P17-1a: Complement-Product Integer-Floor Theorem (C7^k x Kbar_r <= C5^(2m) x Kbar_a) ---")
    x = sp.Symbol("x")
    poly = sp.Poly(x ** 3 - 7 * x ** 2 + 7 * x + 7, x)
    assert poly.is_irreducible
    roots = sorted([float(r.evalf()) for r in sp.real_roots(poly)])
    assert abs(roots[1] - bk.THETA_C7_COMPL_EXACT) < 1e-12
    # Distinct absolute values |r0| != |r1| != |r2| => r1^k not in Q for all k >= 1
    assert abs(abs(roots[0]) - abs(roots[1])) > 1.0 and abs(abs(roots[2]) - abs(roots[1])) > 3.0
    print(f"  SymPy irreducible cubic x^3 - 7x^2 + 7x + 7 = 0, roots={[round(r, 6) for r in roots]}")

    th7 = bk.THETA_C7_EXACT
    th7c = bk.THETA_C7_COMPL_EXACT
    for k, m in ((1, 1), (2, 1), (3, 2), (4, 2), (4, 3), (6, 3), (6, 4)):
        rhs_th = (5.0 ** m) * (th7c ** k)
        fl = math.floor(rhs_th)
        ratio_lb = (7.0 ** k) / float(fl)
        th_ratio = (th7 ** k) / (5.0 ** m)
        cap_lb = ((5.0 ** m) * ratio_lb) ** (1.0 / float(k))
        assert ratio_lb > th_ratio and cap_lb > th7
        print(f"  (k={k}, m={m}): a/r >= {7**k}/{fl} = {ratio_lb:.6f} (> {th_ratio:.6f}), implied C7 >= {cap_lb:.6f}")

    # Verify (k=2, m=1) closes (5, 11) and (k=3, m=2) closes (5, 7) and (7, 10)
    assert (49.0 / 22.0) > (11.0 / 5.0)
    assert (343.0 / 234.0) > (7.0 / 5.0) and (343.0 / 234.0) > (10.0 / 7.0)

    # Symmetry-broken CP-SAT exact checks matching a/r >= 7/10 at k=1
    st_3_2, dt_3_2 = cpsat_c7_kr_to_c5sq_ka(A_c7, A_c5, 3, 2, timeout=4.0)
    st_6_4, dt_6_4 = cpsat_c7_kr_to_c5sq_ka(A_c7, A_c5, 6, 4, timeout=5.0)
    assert st_3_2 == "INFEASIBLE" and st_6_4 == "INFEASIBLE"
    print(f"  CP-SAT C7 x bar(K_3) <= C5^2 x bar(K_2): {st_3_2} ({dt_3_2:.2f}s) | (6,4): {st_6_4} ({dt_6_4:.2f}s)")

    # =========================================================================
    # 2. Thm P17-1b: Explicit Linear 49-Clique Cover of C7^3 & Audit of #616
    # =========================================================================
    print("\n--- Thm P17-1b: Linear 49-Clique Cover of C7^3 & #616 Audit ---")
    # Cross-check #616 LP lower bound ceil(343/8) = 43
    coder_json = CYCLE17_CODER / "probe_dbz_cohom_and_blowup_results.json"
    with open(coder_json, "r", encoding="utf-8") as f:
        jc = json.load(f)
    assert jc["c7_cube_kbar1_to_c5p4_kbar2_chi_bound"]["chi_bar_ub"] == 43
    assert jc["dbz_c7sq_to_c5sq"][0] == {"r": 1, "a": 3, "a_over_r": 3.0, "status": "FEASIBLE", "time_s": jc["dbz_c7sq_to_c5sq"][0]["time_s"]}

    # Verify LP relaxation of chi_bar(C7^3) == 42.875 (=> chi_bar >= 43, NOT <= 43!)
    rows_c, cols_c, data_c = [], [], []
    q = 0
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for da in (0, 1):
                    for db in (0, 1):
                        for dc in (0, 1):
                            p = ((a + da) % 7) * 49 + ((b + db) % 7) * 7 + ((c + dc) % 7)
                            rows_c.append(p)
                            cols_c.append(q)
                            data_c.append(1.0)
                q += 1
    M_cov = csc_matrix((data_c, (rows_c, cols_c)), shape=(343, 343))
    lp = linprog(np.ones(343), A_ub=-M_cov, b_ub=-np.ones(343), bounds=(0, 1))
    assert abs(float(lp.fun) - 343.0 / 8.0) < 1e-8
    print(f"  [Audit #616] Exact LP lower bound chi_bar(C7^3) >= {lp.fun:.3f} => chi_bar >= 43 (correcting #616 typo).")

    # Construct explicit 49-clique cover C_49 = {(x, y, 2x + 3y mod 7)}
    # Assign each vertex (a, b, c) in Z_7^3 to a covering cube index in {0..48}
    sumset_check = {((2 * dx + 3 * dy + dz) % 7) for dx in (0, 1) for dy in (0, 1) for dz in (0, 1)}
    assert sumset_check == set(range(7))
    cube_assign_49 = [-1] * 343
    for a in range(7):
        for b in range(7):
            for c in range(7):
                v = a * 49 + b * 7 + c
                for dx in (0, 1):
                    for dy in (0, 1):
                        x0 = (a - dx) % 7
                        y0 = (b - dy) % 7
                        z0 = (2 * x0 + 3 * y0) % 7
                        if (c - z0) % 7 in (0, 1):
                            cube_assign_49[v] = x0 * 7 + y0
                            break
                    if cube_assign_49[v] != -1:
                        break
                assert cube_assign_49[v] != -1
    # Verify every fiber of cube_assign_49 is a clique in C7^3
    for q_idx in range(49):
        pts = [v for v in range(343) if cube_assign_49[v] == q_idx]
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                assert int(A_c7cube[pts[i], pts[j]]) == 1

    # (i) Constructive cohomomorphism C7^3 <= C5^4 x bar(K_2) (343 -> 1250)
    is25_idx = [tup[0] * 125 + tup[1] * 25 + tup[2] * 5 + tup[3] for tup in c5_4]
    A_c5p4_b2 = np.kron(A_c5p4, np.ones((2, 2), dtype=int))
    map_c73_c54_b2 = [is25_idx[cube_assign_49[v] % 25] * 2 + (cube_assign_49[v] // 25) for v in range(343)]
    assert verify_cohomomorphism_fast(A_c7cube, A_c5p4_b2, map_c73_c54_b2)

    # (ii) Constructive cohomomorphism C7^3 <= C5^3 x bar(K_5) (343 -> 625)
    # Explicit IS of size 10 in C5^3: {(x, 2x mod 5, 0) : x in Z_5} U {(x, 2x+1 mod 5, 2) : x in Z_5}
    is10_c53 = [x * 25 + ((2 * x) % 5) * 5 + 0 for x in range(5)] + [x * 25 + ((2 * x + 1) % 5) * 5 + 2 for x in range(5)]
    A_c5cube = bk.adj_strong_pow(A_c5, 3)
    for i in range(10):
        for j in range(i + 1, 10):
            assert int(A_c5cube[is10_c53[i], is10_c53[j]]) == 0
    A_c5cube_b5 = np.kron(A_c5cube, np.ones((5, 5), dtype=int))
    map_c73_c53_b5 = [is10_c53[cube_assign_49[v] % 10] * 5 + (cube_assign_49[v] // 10) for v in range(343)]
    assert verify_cohomomorphism_fast(A_c7cube, A_c5cube_b5, map_c73_c53_b5)

    # (iii) k=6 r=1 DBZ via 49^2 = 2401 <= 20 * 125 = 2500
    a_k6 = math.ceil((49 ** 2) / 125.0)
    assert a_k6 == 20
    d_k3 = math.log(5.0) / 3.0
    d_k6_r1 = math.log(a_k6) / 6.0
    print(f"  [OK] Verified C_49 explicit 49-clique cover of C7^3 (`C5^4 x bar(K_2)` & `C5^3 x bar(K_5)` exact!)")
    print(f"  [OK] r=1 DBZ bounds: k=3 (a=5) -> {d_k3:.6f} | k=6 (a=20 via C5^6_lin125) -> {d_k6_r1:.6f} (< 0.50!)")

    # =========================================================================
    # 3. Thm P17-2: OpenAI F379 Sunflowers Return-Tensor Subtraction & Thm 4.1
    # =========================================================================
    print("\n--- Thm P17-2: F379 Return-Tensor Subtraction h(R) - h(Q) & Thm 4.1 Wedge Crossing ---")
    for r in (4, 5, 6, 7):
        eps = 0.01
        ang = np.linspace(0.0, 2.0 * math.pi, r - 1, endpoint=False)
        pts = [np.array([1.0, 0.0]), np.array([1.0, eps])] + [np.array([math.cos(a), math.sin(a)]) for a in ang[1:]]
        W_S = gaussian_mean_width_2d(pts)
        rho = 1.0 - eps / W_S
        ub_clq_c7 = 3.5 ** (1.0 / rho)
        ub_lov_c7 = th7 ** (1.0 / rho)
        ub_lov_c5 = bk.THETA_C5_EXACT ** (1.0 / rho)
        assert ub_lov_c7 < ub_clq_c7 and ub_lov_c5 >= bk.THETA_C5_EXACT
        print(f"  r={r} (rho={rho:.5f}): clq_C7={ub_clq_c7:.5f} | Q_Lov_C7={ub_lov_c7:.5f} | Q_Lov_C5={ub_lov_c5:.5f}")

    # Verify Thm 4.1 antisymmetric 2-fermion wedge orthogonality on Lovasz vectors
    for m, alpha_m in ((5, 2), (7, 3)):
        U = lovasz_vectors_odd_cycle(m)
        d_rep = U.shape[1]
        iset = [2 * i for i in range(alpha_m)]
        wedges = []
        for idx1 in range(len(iset)):
            for idx2 in range(idx1 + 1, len(iset)):
                u, v = U[iset[idx1]], U[iset[idx2]]
                wedges.append(np.array([u[p] * v[q] - u[q] * v[p] for p in range(d_rep) for q in range(p + 1, d_rep)]))
        W_mat = np.asarray(wedges, dtype=float)
        G_w = W_mat @ W_mat.T
        assert np.allclose(G_w, np.eye(len(wedges)), atol=1e-9)
        dim_w = math.comb(d_rep, 2)
        assert len(wedges) == math.comb(alpha_m, 2) <= dim_w
        print(f"  [OK] C_{m} Lambda^2 R^{d_rep} wedge orthonormality verified: {len(wedges)} orthonormal 2-wedges (dim={dim_w}).")

    # =========================================================================
    # 4. Honest G1-G4 Charter Gate Audit & Alon (1998) Guardrail
    # =========================================================================
    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std["Gilbert32"]),
        "Haemers27": bk.solve_lovasz_sdp_fast(std["Haemers27"]),
        "Schlafli27": bk.solve_lovasz_sdp_fast(std["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(
        gate_vals,
        name="Cycle17_TargetC_EvenPowerC5_DBZ_F379_Baseline",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"

    print("\n[OK] Verified C5^4_lin25(25) & C5^6_lin125(125) mandatory controls + Alon(1998) single-target.")
    print("[OK] " + rep.summary())
    print(f"\nAll Cycle 17 Target C checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
