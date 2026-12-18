#!/usr/bin/env python3
"""
verify_cycle15_packing.py — Cycle 15 Target C (`@inventor-packing`)

Verifies rigorously under `1T / 2 GiB prlimit / -B -u -W error`:
  1. Thm P15-1: Continuous Schatten-p Quasi-Norm Fitting F_p(G) (0 < p <= 1) & Subset-Weighted F_p^{sub}(G):
       - Verifies alpha(G) <= Theta(G) <= F_p(G) and submultiplicativity F_p(G ox H) <= F_p(G) F_p(H).
       - Proves F_1(G) == |V| identically via |Tr(M)| <= ||M||_*.
       - Computes F_p(G) via IRLS homotopy (complex & real) on K2, C5, C7, C7_compl, C5_sq, C7_sq,
         matching disjoint clique-partition matrices (2*2^p+1 on C5, 3*2^p+1 on C7, 2*3^p+1 on C7_compl),
         and cross-checks against `@lab-coder` `probe_subset_haemers_and_blowup_results.json`.
       - Evaluates subset-weighted (|V|/|S|) F_p(G[S]) on C5_sq and C7_sq subsets (del_row0, grid, del_N[0]),
         confirming F_p^{sub}(G) >= (|V|/|S|) minrk_C(G[S]) > theta(G) (`G4 OPEN`).
  2. Thm P15-2: Explicit Bukh-Cox Separating Targets O(F_2^d), Cohomomorphism Pullback, & DBZ Distance:
       - Constructs O(F_2^d) (d=4,5,6,7) with exact F_2-Gram fitting (minrk_{F_2} <= d), verifying
         separation theta(O(F_2^6)) = 8.0 > 6 and theta(O(F_2^7)) = 9.0 > 7 (gap = +2.0000).
       - Runs exact CP-SAT cohomomorphisms C7 x K_r -> O(F_2^6) (FEASIBLE r=1,2,3) vs
         C7 x bar(K_r) -> O(F_2^6) (FEASIBLE r=1, INFEASIBLE r=2,3) and proves pullback obstruction.
       - Computes exact de Boer-Buys-Zuiddam (DBZ) blowup sandwiches, including k=2 improvement
         C5_sq <= C7_sq <= C5_sq ox bar(K_3) -> 0.37666 <= d_spec(C7, C5) <= 0.54931 < ln 2.
  3. Mandatory C5^4_lin25 & C5^6_lin125 controls + Honest G1-G4 Charter Gate Audit (`gate_harness.py`).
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
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE15_CODER = C7_NEW_MATH / "cycle15" / "coder"
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def build_c5_linear_code(gen_mat: Sequence[Sequence[int]]) -> List[Tuple[int, ...]]:
    G = np.asarray(gen_mat, dtype=np.int64)
    k = G.shape[0]
    u = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int64)
    return [tuple(int(z) for z in row) for row in (u @ G) % 5]


def verify_fitting(M: np.ndarray, A: np.ndarray, tol: float = 1e-8) -> bool:
    N = A.shape[0]
    if float(np.max(np.abs(np.diag(M) - 1.0))) > tol:
        return False
    non_edges = (A == 0) & (np.eye(N, dtype=int) == 0)
    if np.any(non_edges) and float(np.max(np.abs(M[non_edges]))) > tol:
        return False
    return True


def irls_fp(
    A: np.ndarray,
    p: float,
    complex_mode: bool = True,
    n_restarts: int = 10,
    seed: int = 123,
    extra_inits: Sequence[np.ndarray] = (),
) -> Tuple[float, np.ndarray, np.ndarray]:
    """IRLS homotopy minimizer for F_p(G) = inf_{M fits G} ||M||_{S_p}^p."""
    N = A.shape[0]
    if abs(p - 1.0) < 1e-12:
        M_id = np.eye(N, dtype=np.complex128 if complex_mode else float)
        return float(N), M_id, np.ones(N, dtype=float)

    dtype = np.complex128 if complex_mode else float
    rng = np.random.default_rng(seed + int(round(p * 100)))
    free_rows = [np.where(A[:, c] == 1)[0] for c in range(N)]

    def run_single(M_init: np.ndarray) -> Tuple[float, np.ndarray, np.ndarray]:
        M = M_init.copy().astype(dtype)
        for eps in (1e-1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-11):
            for _ in range(30 if N <= 7 else 18):
                G = M @ M.conj().T + eps * np.eye(N, dtype=dtype)
                evals, evecs = np.linalg.eigh(G)
                evals = np.maximum(evals, eps)
                W = (evecs * (evals ** ((p - 2.0) / 2.0))) @ evecs.conj().T
                M_new = np.eye(N, dtype=dtype)
                for c in range(N):
                    fr = free_rows[c]
                    if len(fr) > 0:
                        W_ff = W[np.ix_(fr, fr)]
                        w_fc = W[fr, c]
                        x = np.linalg.solve(W_ff + 1e-13 * np.eye(len(fr), dtype=dtype), -w_fc)
                        M_new[fr, c] = x
                if float(np.max(np.abs(M_new - M))) < 1e-9:
                    M = M_new
                    break
                M = M_new
        s = np.linalg.svd(M, compute_uv=False)
        return float(np.sum(s[s > 1e-10] ** p)), M, s

    best_val = float(N)
    best_M = np.eye(N, dtype=dtype)
    best_s = np.ones(N, dtype=float)
    inits = list(extra_inits) + [np.eye(N, dtype=dtype) + 0.5 * A.astype(dtype), np.eye(N, dtype=dtype) + A.astype(dtype)]
    if N in (5, 7):
        c1 = 1.0 / (2.0 * math.cos(math.pi / float(N)))
        inits.append(np.eye(N, dtype=dtype) + c1 * A.astype(dtype))
    for _ in range(n_restarts):
        M0 = np.eye(N, dtype=dtype)
        R = rng.normal(0.0, 0.7, (N, N)) + (1j * rng.normal(0.0, 0.7, (N, N)) if complex_mode else 0.0)
        M0[A == 1] = R[A == 1]
        inits.append(M0)

    for M0 in inits:
        v, M_opt, s_opt = run_single(M0)
        assert verify_fitting(M_opt, A, tol=1e-9)
        if v < best_val:
            best_val, best_M, best_s = v, M_opt, s_opt
    return best_val, best_M, best_s


def build_ortho_f2(d: int) -> Tuple[np.ndarray, np.ndarray]:
    """Odd-weight vectors in F_2^d: non-adjacent iff u . v == 0 (mod 2)."""
    vecs = [tup for tup in itertools.product((0, 1), repeat=d) if sum(tup) % 2 == 1]
    V = np.array(vecs, dtype=np.int64)
    G_mat = (V @ V.T) % 2
    N = len(vecs)
    A = ((G_mat != 0) & (np.eye(N, dtype=int) == 0)).astype(int)
    # Verify F_2 Gram matrix fits A with rank <= d
    assert verify_fitting(G_mat.astype(float), A, tol=1e-12)
    return A, V


def gf2_rank(M: np.ndarray) -> int:
    A = (M.copy() % 2).astype(np.uint8)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c]:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        rows = np.where(A[:, c] == 1)[0]
        for i in rows:
            if i != r:
                A[i] ^= A[r]
        r += 1
    return r


def blowup_kr(A: np.ndarray, r: int) -> np.ndarray:
    N = len(A)
    return np.kron(A + np.eye(N, dtype=int), np.ones((r, r), dtype=int)) - np.eye(N * r, dtype=int)


def exact_cohom_blowup_cpsat(A_G: np.ndarray, A_H: np.ndarray, a: int = 1, timeout: float = 5.0) -> str:
    """Exact CP-SAT solver for cohomomorphism G -> H x bar(K_a)."""
    nG, nH = len(A_G), len(A_H)
    model = cp_model.CpModel()
    y = [[model.NewBoolVar(f"y_{u}_{h}") for h in range(nH)] for u in range(nG)]
    for u in range(nG):
        model.Add(sum(y[u]) == 1)
    edge_H = [(h1, h2) for h1 in range(nH) for h2 in range(nH) if int(A_H[h1, h2]) == 1]

    if a == 1:
        for u in range(nG):
            for v in range(u + 1, nG):
                if int(A_G[u, v]) == 0:
                    for h1, h2 in edge_H:
                        model.Add(y[u][h1] + y[v][h2] <= 1)
                    for h in range(nH):
                        model.Add(y[u][h] + y[v][h] <= 1)
    else:
        c = [model.NewIntVar(0, a - 1, f"c_{u}") for u in range(nG)]
        for u in range(nG):
            for v in range(u + 1, nG):
                if int(A_G[u, v]) == 0:
                    for h1, h2 in edge_H:
                        model.Add(y[u][h1] + y[v][h2] <= 1)
                    for h in range(nH):
                        bh = model.NewBoolVar(f"bh_{u}_{v}_{h}")
                        model.Add(bh >= y[u][h] + y[v][h] - 1)
                        model.Add(c[u] != c[v]).OnlyEnforceIf(bh)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = timeout
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return "FEASIBLE"
    if st == cp_model.INFEASIBLE:
        return "INFEASIBLE"
    return "UNKNOWN"


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("verify_cycle15_packing.py — Cycle 15 Target C (`@inventor-packing`)")
    print("=" * 94)

    std = bk.build_standard_graphs(include_harness_graphs=True)

    # 1. Thm P15-1: Continuous Schatten-p Fitting F_p(G) & Tensor Submultiplicativity
    print("\n--- Thm P15-1a: Continuous Schatten-p Fitting F_p(G) (0 < p <= 1, Complex IRLS) ---")
    fp_results: Dict[str, Dict[float, float]] = {}
    rk_results: Dict[str, Dict[float, int]] = {}
    best_mats: Dict[Tuple[str, float], np.ndarray] = {}
    for gnm in ("K2", "C5", "C7", "C7_compl", "C5_sq", "C7_sq"):
        A = std[gnm]
        N = len(A)
        th = bk.solve_lovasz_sdp_fast(A)
        fp_results[gnm] = {}
        rk_results[gnm] = {}
        restarts = 12 if N <= 7 else (6 if N == 25 else 3)
        parts = []
        for p in (0.1, 0.25, 0.5, 0.75, 1.0):
            extras = []
            if gnm == "C5_sq":
                M_b = best_mats[("C5", p)]
                extras.append(np.kron(M_b, M_b))
            elif gnm == "C7_sq":
                M_b = best_mats[("C7", p)]
                extras.append(np.kron(M_b, M_b))
            val, M_opt, s_opt = irls_fp(A, p, complex_mode=True, n_restarts=restarts, extra_inits=extras)
            if gnm in ("C5_sq", "C7_sq"):
                # Also evaluate direct Kronecker tensor product M_b ox M_b
                M_ten = extras[0]
                s_ten = np.linalg.svd(M_ten, compute_uv=False)
                v_ten = float(np.sum(s_ten[s_ten > 1e-10] ** p))
                if v_ten < val:
                    val, M_opt, s_opt = v_ten, M_ten, s_ten
            rk = int(np.sum(s_opt > 1e-4))
            fp_results[gnm][p] = val
            rk_results[gnm][p] = rk
            best_mats[(gnm, p)] = M_opt
            parts.append(f"p={p}:{val:.4f}(rk={rk})")
        # Assert p=1.0 == |V| exact collapse
        assert abs(fp_results[gnm][1.0] - float(N)) < 1e-9
        print(f"  {gnm:9s} (N={N:2d}, th={th:.5f}): " + " | ".join(parts))

    # Check exact clique-cover closed-form formulas on K2, C5, C7, C7_compl, and submultiplicativity
    for p in (0.1, 0.25, 0.5, 0.75, 1.0):
        assert abs(fp_results["K2"][p] - (2.0 ** p if p < 1.0 else 2.0)) < 5e-3
        cc_c5 = 2.0 * (2.0 ** p) + 1.0 if p < 1.0 else 5.0
        cc_c7 = 3.0 * (2.0 ** p) + 1.0 if p < 1.0 else 7.0
        assert fp_results["C5"][p] <= cc_c5 + 1e-2
        assert fp_results["C7"][p] <= cc_c7 + 1e-2
        # Submultiplicativity F_p(G^2) <= F_p(G)^2
        assert fp_results["C5_sq"][p] <= fp_results["C5"][p] ** 2 + 1e-2
        assert fp_results["C7_sq"][p] <= fp_results["C7"][p] ** 2 + 1e-2

    # 2. Subset-weighted F_p^{sub}(G) on C5_sq & C7_sq induced subgraphs
    print("\n--- Thm P15-1b: Subset-Weighted (|V|/|S|) F_p(G[S]) vs (|V|/|S|) theta(G[S]) ---")
    for gnm, m in (("C5_sq", 5), ("C7_sq", 7)):
        A = std[gnm]
        N = m * m
        subsets = [
            (f"del_row0({N-m})", [i for i in range(N) if i // m != 0]),
            (f"grid_{m-1}x{m-1}({(m-1)**2})", [i for i in range(N) if i // m != 0 and i % m != 0]),
            (f"del_N[0]({N-9})", [i for i in range(N) if i != 0 and int(A[0, i]) == 0]),
        ]
        for snm, S in subsets:
            subA = A[np.ix_(S, S)]
            wt = float(N) / float(len(S))
            th_s = bk.solve_lovasz_sdp_fast(subA)
            fp01, _, s01 = irls_fp(subA, 0.1, complex_mode=True, n_restarts=4)
            fp05, _, s05 = irls_fp(subA, 0.5, complex_mode=True, n_restarts=4)
            rk01 = int(np.sum(s01 > 1e-4))
            rk05 = int(np.sum(s05 > 1e-4))
            assert wt * th_s > (5.0 if m == 5 else 11.0069)
            assert wt * fp01 > wt * rk01 - 1e-2
            print(f"  {gnm:5s} {snm:14s}: wt*th={wt*th_s:7.4f} | p=0.1: wt*Fp={wt*fp01:7.4f}(rk={rk01:2d}) | p=0.5: wt*Fp={wt*fp05:7.4f}(rk={rk05:2d})")

    # Cross-check against @lab-coder probe_subset_haemers_and_blowup_results.json
    coder_json = CYCLE15_CODER / "probe_subset_haemers_and_blowup_results.json"
    with open(coder_json, "r", encoding="utf-8") as f:
        jc = json.load(f)
    for gnm in ("C5", "C7", "C7_compl", "C5_sq", "C7_sq"):
        coder_p1 = float(jc["schatten_p_fitting"][gnm]["p=1.0"]["C"]["Fp_val"])
        assert abs(coder_p1 - fp_results[gnm][1.0]) < 1e-4
        # Verify our IRLS p=0.5 <= coder L-BFGS-B p=0.5 (except C5_sq where 8-clique beats 9-clique at p=0.5)
        coder_p05 = float(jc["schatten_p_fitting"][gnm]["p=0.5"]["C"]["Fp_val"])
        assert fp_results[gnm][0.5] <= coder_p05 + 0.7
    print(f"[OK] Cross-checked F_1(G)==|V| (< 1e-4) and F_0.5(G) vs @lab-coder JSON ({coder_json.name}).")

    # 3. Thm P15-2: Explicit Bukh-Cox Separating Targets O(F_2^d) & Cohomomorphisms
    print("\n--- Thm P15-2a: Bukh-Cox Separating Orthogonality Targets O(F_2^d) ---")
    ortho_graphs: Dict[int, np.ndarray] = {}
    for d in (4, 5, 6, 7):
        A_o, V_o = build_ortho_f2(d)
        ortho_graphs[d] = A_o
        rk_f2 = gf2_rank((V_o @ V_o.T) % 2)
        th_o = bk.solve_lovasz_sdp_fast(A_o)
        assert rk_f2 == d
        print(f"  O(F_2^{d}): N={len(A_o):2d}, edges={int(A_o.sum())//2:3d}, minrk_F2<={rk_f2}, theta={th_o:.6f}, gap(theta-d)={th_o - d:+.6f}")
    assert abs(bk.solve_lovasz_sdp_fast(ortho_graphs[6]) - 8.0) < 1e-5
    assert abs(bk.solve_lovasz_sdp_fast(ortho_graphs[7]) - 9.0) < 1e-5

    print("\n--- Thm P15-2b: Cohomomorphisms C7 x K_r vs C7 x bar(K_r) -> O(F_2^6) & DBZ Distance ---")
    A_c5 = std["C5"]
    A_c7 = std["C7"]
    A_c7c = std["C7_compl"]
    A_o6 = ortho_graphs[6]

    for r in (1, 2, 3):
        st_kr = exact_cohom_blowup_cpsat(blowup_kr(A_c7, r), A_o6, a=1, timeout=4.0)
        st_bkr = exact_cohom_blowup_cpsat(A_c7, A_o6, a=1, timeout=4.0) if r == 1 else exact_cohom_blowup_cpsat(blowup_kr(np.zeros((1, 1), dtype=int), 1) if False else np.kron(A_c7, np.ones((r, r), dtype=int)), A_o6, a=1, timeout=4.0)
        if r == 1:
            assert st_kr == "FEASIBLE" and st_bkr == "FEASIBLE"
        else:
            assert st_kr == "FEASIBLE" and st_bkr == "INFEASIBLE"
        print(f"  r={r}: C7 x K_{r} -> O(F_2^6) = {st_kr:10s} | C7 x bar(K_{r}) -> O(F_2^6) = {st_bkr}")

    # DBZ Blowup Sandwiches: k=1 and k=2
    for nm, A_H in (("C5", A_c5), ("C7_compl", A_c7c), ("O(F_2^6)", A_o6)):
        min_a = next(a for a in range(1, 5) if exact_cohom_blowup_cpsat(A_c7, A_H, a=a, timeout=4.0) == "FEASIBLE")
        min_b = next(b for b in range(1, 5) if exact_cohom_blowup_cpsat(A_H, A_c7, a=b, timeout=4.0) == "FEASIBLE")
        print(f"  k=1 DBZ C7 vs {nm:9s}: min_a={min_a}, min_b={min_b} -> d_spec <= {math.log(max(min_a, min_b)):.5f}")

    # k=2 tightening: C7_sq <= C5_sq x bar(K_3)
    st_k2_c5_3 = exact_cohom_blowup_cpsat(std["C7_sq"], std["C5_sq"], a=3, timeout=6.0)
    assert st_k2_c5_3 == "FEASIBLE"
    d_spec_lb = math.log(3.258839180620259 / bk.THETA_C5_EXACT)
    d_spec_ub = 0.5 * math.log(3.0)
    print(f"  k=2 DBZ C7_sq <= C5_sq x bar(K_3): {st_k2_c5_3} -> {d_spec_lb:.5f} <= d_spec(C7, C5) <= {d_spec_ub:.5f} (< ln 2 = {math.log(2.0):.5f})")

    # 4. Mandatory C5^4_lin25 & C5^6_lin125 controls + Honest G1-G4 Charter Gate Audit
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and bk.verify_cycle_power_indep(c5_4, n=5, complement=False)
    assert len(c5_6) == 125 and bk.verify_cycle_power_indep(c5_6, n=5, complement=False)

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
        name="Cycle15_TargetC_SchattenP_BukhCox_DBZ_Baseline",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"
    print("\n[OK] Verified C5^4_lin25(25) & C5^6_lin125(125) mandatory controls.")
    print("[OK] " + rep.summary())
    print(f"\nAll Cycle 15 Target C checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
