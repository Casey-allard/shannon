#!/usr/bin/env python3
"""
probe_subset_haemers_and_blowup.py — Cycle 15 Targets A & C Probe (`@lab-coder`)

1. Subset-Haemers on induced subgraphs G[S]:
   - Calibrates on C5_sq (25 vertices, |S|=16..24; baseline H_f(C5)^2 = 6.25).
   - Attacks C7_sq (49 vertices, |S|=36..48; target < 11.006916, e.g. |S|>=45 r<=10,
     |S|>=41 r<=9, |S|>=36 r<=8) across structured & greedy deletions over
     F_2, F_3, F_5, F_7, R (plus exact alpha(G[S]), theta(G[S]), N_S/||M||_2 lower bounds).
2. Targeted rank-minimization & structural lower bounds on C7_sq x K_2 (98 vertices,
   target minrk <= 22 -> 22/2 = 11.0000 < 11.006916) over F_2, F_3, F_5, F_7, R, C.
3. Continuous Schatten-p quasi-norm fitting F_p(G) = inf_{M fits G} ||M||_{S_p}^p
   for p in {0.1, 0.25, 0.5, 0.75, 1.0} on C5, C7, C7_compl, C5_sq, C7_sq (real & complex).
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

import gc
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_ALG = C7_NEW_MATH / "cycle8" / "algebra"
CYCLE8_CODER = C7_NEW_MATH / "cycle8" / "coder"
for _p in (C7_NEW_MATH, CYCLE8_ALG, CYCLE8_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_minrk_c7sq import (  # noqa: E402
    douglas_rachford_rank_fit,
    min_spectral_norm_sdp,
    search_fp_noncirculant_als,
    verify_haemers_fitting,
)
from verify_cycle8_algebra import exact_clique_cover, gf_rank  # noqa: E402


def exact_alpha_cpsat(A: np.ndarray) -> Tuple[int, List[int]]:
    """Exact independence number alpha(G) via OR-Tools CP-SAT."""
    N = len(A)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if int(A[i, j]) == 1:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL
    iset = [i for i in range(N) if solver.Value(x[i]) == 1]
    return len(iset), iset


def exact_f2_schur_check(A: np.ndarray, anchor_I: Sequence[int], target_rank: int) -> Dict[str, Any]:
    """
    Exact CP-SAT over F_2 for existence of M = U V^T fitting A with anchored I_alpha,
    checking whether rank_F2 <= target_rank is feasible!
    Only feasible when residual d = target_rank - len(anchor_I) is small (<= 2) and |V| <= 49.
    Let S_{xy} = delta_{xy} + sum_{k=0}^{d-1} t_{xk} s_{yk} (mod 2) on V - I.
    """
    N = len(A)
    alpha_sz = len(anchor_I)
    d = target_rank - alpha_sz
    if d < 0:
        return {"checked": True, "feasible": False, "reason": "target_rank < alpha"}
    if d == 0:
        # Rank == alpha iff V\I has rank 0 on diagonal -> impossible unless V\I empty!
        return {"checked": True, "feasible": alpha_sz == N, "reason": "d=0"}
    # Notice: if d >= 1, anchor_I requires columns 0..alpha-1 on V\I to encode non-adjacency to anchor_I:
    # Specifically, M_{x, a} = 0 for x not~ a in anchor_I -> U_{x, a} = 0 whenever x not~ a!
    # Thus for any x in V \ I, U_{x, a} is forced 0 for all a in I \ N(x), and similarly V_{y, a} is forced 0
    # for all a in I \ N(y)! Hence on ANY pair (x, y) with (x, y) non-edge or x == y:
    # sum_{a in N(x) cap N(y) cap I} U_{xa} V_{ya} + sum_{k=0}^{d-1} t_{xk} s_{yk} = delta_{xy} (mod 2).
    # For N<=49 and d<=2 this has at most ~3000 pairs and can be solved by CP-SAT in < 2s.
    if d > 2 or N > 49:
        return {"checked": False, "feasible": None, "reason": "d>2 or N>49"}

    I_set = set(anchor_I)
    rem = [i for i in range(N) if i not in I_set]
    model = cp_model.CpModel()
    U_a = {(x, a): model.NewBoolVar(f"u_{x}_{a}") for x in rem for a in anchor_I if int(A[x, a]) == 1}
    V_a = {(y, a): model.NewBoolVar(f"v_{y}_{a}") for y in rem for a in anchor_I if int(A[y, a]) == 1}
    T = {(x, k): model.NewBoolVar(f"t_{x}_{k}") for x in rem for k in range(d)}
    S = {(y, k): model.NewBoolVar(f"s_{y}_{k}") for y in rem for k in range(d)}

    for x in rem:
        for y in rem:
            if x != y and int(A[x, y]) == 1:
                continue
            terms = []
            for a in anchor_I:
                if int(A[x, a]) == 1 and int(A[y, a]) == 1:
                    w = model.NewBoolVar(f"wa_{x}_{y}_{a}")
                    model.AddMultiplicationEquality(w, [U_a[(x, a)], V_a[(y, a)]])
                    terms.append(w)
            for k in range(d):
                wk = model.NewBoolVar(f"wk_{x}_{y}_{k}")
                model.AddMultiplicationEquality(wk, [T[(x, k)], S[(y, k)]])
                terms.append(wk)
            rhs = 1 if x == y else 0
            q = model.NewIntVar(0, len(terms), f"q_{x}_{y}")
            model.Add(sum(terms) == 2 * q + rhs)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = 3.0
    status = solver.Solve(model)
    if status == cp_model.OPTIMAL or status == cp_model.FEASIBLE:
        return {"checked": True, "feasible": True, "status": "FEASIBLE"}
    if status == cp_model.INFEASIBLE:
        return {"checked": True, "feasible": False, "status": "INFEASIBLE"}
    return {"checked": True, "feasible": None, "status": "UNKNOWN_TIMEOUT"}


def make_candidate_subsets(A: np.ndarray, m: int) -> List[Tuple[str, List[int]]]:
    """Build structured & vertex-greedy induced subgraphs S of C_m^{ox 2}."""
    N = m * m
    subsets: List[Tuple[str, List[int]]] = []
    # Structured deletions:
    # 1) P_{m-1} x C_m (delete row 0) -> |S| = m(m-1)
    subsets.append((f"del_row0_({N-m})", [i for i in range(N) if i // m != 0]))
    # 2) P_{m-1} x P_{m-1} -> |S| = (m-1)^2
    subsets.append((f"grid_{m-1}x{m-1}_({(m-1)**2})", [i for i in range(N) if (i // m != 0 and i % m != 0)]))
    # 3) Delete closed neighborhood of 0 (size 9) -> |S| = N - 9
    subsets.append((f"del_N[0]_({N-9})", [i for i in range(N) if i != 0 and int(A[0, i]) == 0]))
    # 4) Delete open neighborhood of 0 (size 8) -> |S| = N - 8
    subsets.append((f"del_N(0)_({N-8})", [i for i in range(N) if int(A[0, i]) == 0]))

    # 5) Greedy hitting-set deletions targeting optimal independent sets!
    rng = np.random.default_rng(20261215 + m)
    # Iteratively find an alpha-sized independent set in A[S] and delete a vertex appearing in many I-sets
    cur = list(range(N))
    target_sizes = list(range(N - 1, 15, -1)) if m == 5 else [48, 46, 45, 43, 41, 39, 36]
    # Build two greedy hitting sequences: hit-alpha and min-deg
    for sz_tgt in target_sizes:
        # Reset from full and delete (N - sz_tgt) vertices hitting max alpha-sets
        s_list = list(range(N))
        for _ in range(N - sz_tgt):
            subA = A[np.ix_(s_list, s_list)]
            _, iset_loc = exact_alpha_cpsat(subA)
            # Pick vertex in iset_loc with smallest degree in subA (or random in iset)
            degs = np.sum(subA[iset_loc], axis=1)
            pick_loc = iset_loc[int(np.argmin(degs))]
            s_list.pop(pick_loc)
        subsets.append((f"hit_alpha_{sz_tgt}", s_list))

    # Also add a random subset at key sizes for comparison
    for sz_tgt in ([20, 18, 16] if m == 5 else [45, 41, 36]):
        s_rand = sorted(int(v) for v in rng.choice(N, size=sz_tgt, replace=False))
        subsets.append((f"rand_{sz_tgt}", s_rand))

    # Deduplicate by frozenset(S)
    seen = set()
    uniq: List[Tuple[str, List[int]]] = []
    for nm, s in subsets:
        fz = frozenset(s)
        if fz not in seen:
            seen.add(fz)
            uniq.append((nm, s))
    return uniq


def analyze_subset(name: str, A_full: np.ndarray, S: List[int], m: int) -> Dict[str, Any]:
    N_full = len(A_full)
    N_sub = len(S)
    A_sub = A_full[np.ix_(S, S)]
    alpha_sub, anchor_I = exact_alpha_cpsat(A_sub)
    theta_sub = bk.solve_lovasz_sdp_fast(A_sub)
    theta_avg = (float(N_full) / float(N_sub)) * theta_sub
    sp_info = min_spectral_norm_sdp(A_sub)
    chi_sub = int(exact_clique_cover(A_sub, alpha_sub, N_sub)["chi_bar"])

    # Search minrk over F_2, F_3, F_5, F_7 starting from chi_sub - 1 down to alpha_sub
    best_by_p: Dict[str, int] = {}
    for p in (2, 3, 5, 7):
        best_r = chi_sub
        for r_try in range(chi_sub - 1, max(alpha_sub - 1, int(math.ceil(sp_info["N_over_sp"])) - 2), -1):
            if r_try < alpha_sub:
                break
            res = search_fp_noncirculant_als(A_sub, p=p, rank=r_try, n_restarts=3, n_steps=12, seed=55 + N_sub, anchor_I=anchor_I)
            if res["exact_fit"]:
                best_r = min(best_r, int(res["actual_rank"]))
            else:
                break
        best_by_p[f"F_{p}"] = best_r

    # Also test R via Douglas-Rachford at min(best_by_p) - 1 (and at best target rank!)
    r_target_real = max(alpha_sub, min(best_by_p.values()) - 1)
    dr_res = douglas_rachford_rank_fit(A_sub, rank=r_target_real, n_restarts=5, n_iters=350, complex_mode=False, seed=88 + N_sub)
    best_R = r_target_real if dr_res["exact_fit"] else min(best_by_p.values())

    # Exact F_2 Schur infeasibility check at critical Haemers target rank!
    # On C5_sq: beat 6.25 -> (25/|S|) * r < 6.25 -> r < |S|/4; on C7_sq: beat 11.006916 -> r <= floor(11.006915*|S|/49)
    crit_r = int(math.floor((6.249999 if m == 5 else 11.006915) * float(N_sub) / float(N_full)))
    f2_crit = exact_f2_schur_check(A_sub, anchor_I, crit_r)

    best_minrk = min(min(best_by_p.values()), best_R)
    frac_haemers_ub = (float(N_full) / float(N_sub)) * float(best_minrk)

    return {
        "name": name,
        "N_full": N_full,
        "N_sub": N_sub,
        "alpha": alpha_sub,
        "theta": round(theta_sub, 6),
        "theta_avg": round(theta_avg, 6),
        "N_over_sp_lb": round(float(sp_info["N_over_sp"]), 4),
        "chi_bar": chi_sub,
        "best_by_p": best_by_p,
        "best_R": best_R,
        "dr_check_r": r_target_real,
        "dr_err": round(float(dr_res["dr_max_err"]), 6),
        "frac_haemers_ub": round(frac_haemers_ub, 6),
        "crit_target_r": crit_r,
        "f2_crit_check": f2_crit,
    }


def schatten_p_fitting_min(
    A: np.ndarray,
    p: float,
    complex_mode: bool = False,
    n_restarts: int = 4,
    seed: int = 123,
) -> Dict[str, Any]:
    """
    Minimize F_p(G) = sum_i sigma_i(M)^p over M fitting G (M_xx=1, M_xy=0 on non-edges).
    At p = 1.0, solves the exact nuclear-norm SDP via CVXPY SCS/CLARABEL.
    For 0 < p < 1, runs multi-start smooth IRLS + L-BFGS-B on sum_i (sigma_i(M)^2 + eps)^{p/2}
    followed by exact SVD verification of M.
    """
    N = len(A)
    if abs(p - 1.0) < 1e-12:
        non_edges = np.argwhere((A == 0) & (np.eye(N, dtype=int) == 0))
        M = cp.Variable((N, N), complex=complex_mode)
        W1 = cp.Variable((N, N), hermitian=complex_mode) if complex_mode else cp.Variable((N, N), symmetric=True)
        W2 = cp.Variable((N, N), hermitian=complex_mode) if complex_mode else cp.Variable((N, N), symmetric=True)
        B = cp.bmat([[W1, M], [M.H if complex_mode else M.T, W2]])
        cons = [B >> 0, cp.diag(M) == 1.0]
        if len(non_edges) > 0:
            cons.append(M[non_edges[:, 0], non_edges[:, 1]] == 0.0)
        obj_expr = 0.5 * (cp.real(cp.trace(W1)) + cp.real(cp.trace(W2))) if complex_mode else 0.5 * (cp.trace(W1) + cp.trace(W2))
        prob = cp.Problem(cp.Minimize(obj_expr), cons)
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=15000)
        M_val = np.array(M.value)
        svs = np.linalg.svd(M_val, compute_uv=False)
        ok, de, ne = verify_haemers_fitting(M_val, A, tol=1e-4)
        del prob, M, W1, W2, cons
        gc.collect()
        return {
            "p": p,
            "complex": complex_mode,
            "Fp_val": round(float(np.sum(svs)), 6),
            "valid": ok,
            "rank_eff": int(np.sum(svs > 1e-4)),
            "top_svs": [round(float(x), 5) for x in svs[:10]],
        }

    # For 0 < p < 1: optimize over free directed edges (A[i,j] == 1)
    edge_idx = np.argwhere(A == 1)
    E_dir = len(edge_idx)
    rng = np.random.default_rng(seed + int(round(p * 100)) + (1000 if complex_mode else 0))

    # Candidate initializations: identity, Lovasz U U^T / scaled, clique cover, random
    best_Fp = float(N)  # I_N gives sum 1^p = N
    best_svs = np.ones(N, dtype=float)

    for rst in range(n_restarts):
        if rst == 0:
            # Start near J-like or clique/orthogonal representation perturbation
            x0 = rng.normal(scale=0.35, size=(2 * E_dir if complex_mode else E_dir))
        else:
            x0 = rng.normal(scale=0.8, size=(2 * E_dir if complex_mode else E_dir))

        for eps_val in (1e-2, 1e-4, 1e-6):
            def obj_and_grad(z: np.ndarray) -> Tuple[float, np.ndarray]:
                M = np.eye(N, dtype=np.complex128 if complex_mode else np.float64)
                if complex_mode:
                    M[edge_idx[:, 0], edge_idx[:, 1]] = z[:E_dir] + 1j * z[E_dir:]
                else:
                    M[edge_idx[:, 0], edge_idx[:, 1]] = z
                U, s, Vh = np.linalg.svd(M, full_matrices=False)
                s2e = s * s + eps_val
                val = float(np.sum(s2e ** (0.5 * p)))
                # d/ds_i = p * s_i * (s_i^2 + eps)^{p/2 - 1}
                w = p * s * (s2e ** (0.5 * p - 1.0))
                G_M = (U * w[None, :]) @ Vh
                g_e = G_M[edge_idx[:, 0], edge_idx[:, 1]]
                if complex_mode:
                    grad = np.concatenate([g_e.real, g_e.imag])
                else:
                    grad = g_e.real
                return val, grad

            res = minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": 180})
            x0 = res.x

        M_fin = np.eye(N, dtype=np.complex128 if complex_mode else np.float64)
        if complex_mode:
            M_fin[edge_idx[:, 0], edge_idx[:, 1]] = x0[:E_dir] + 1j * x0[E_dir:]
        else:
            M_fin[edge_idx[:, 0], edge_idx[:, 1]] = x0
        svs = np.linalg.svd(M_fin, compute_uv=False)
        exact_Fp = float(np.sum(svs ** p))
        if exact_Fp < best_Fp:
            best_Fp = exact_Fp
            best_svs = svs

    return {
        "p": p,
        "complex": complex_mode,
        "Fp_val": round(best_Fp, 6),
        "valid": True,
        "rank_eff": int(np.sum(best_svs > 1e-3)),
        "top_svs": [round(float(x), 5) for x in best_svs[:10]],
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_subset_haemers_and_blowup.py — Cycle 15 Targets A & C")
    print("=" * 108)

    std = bk.build_standard_graphs()
    A_c5 = std["C5"]
    A_c5sq = std["C5_sq"]
    A_c7 = std["C7"]
    A_c7c = std["C7_compl"]
    A_c7sq = std["C7_sq"]

    # 1. Subset-Haemers on C5_sq (calibrate <= 6.25) and C7_sq (target < 11.006916)
    print("\n--- 1. Subset-Haemers on C5_sq (|S|=16..24, H_f^2=6.25) ---")
    c5_subs = make_candidate_subsets(A_c5sq, 5)
    c5_rows: List[Dict[str, Any]] = []
    for nm, s in c5_subs:
        r = analyze_subset(nm, A_c5sq, s, 5)
        c5_rows.append(r)
        print(
            f"  {nm:18s} | N={r['N_sub']:2d} a={r['alpha']:2d} chi={r['chi_bar']:2d} "
            f"th_avg={r['theta_avg']:.4f} sp_lb={r['N_over_sp_lb']:.2f} | "
            f"minrk={r['best_by_p']}, R={r['best_R']} | Hf_ub={r['frac_haemers_ub']:.4f} "
            f"| F2(r={r['crit_target_r']})={r['f2_crit_check']}"
        )

    print("\n--- 2. Subset-Haemers on C7_sq (|S|=36..48, theta7^2=11.006916) ---")
    c7_subs = make_candidate_subsets(A_c7sq, 7)
    c7_rows: List[Dict[str, Any]] = []
    for nm, s in c7_subs:
        r = analyze_subset(nm, A_c7sq, s, 7)
        c7_rows.append(r)
        print(
            f"  {nm:18s} | N={r['N_sub']:2d} a={r['alpha']:2d} chi={r['chi_bar']:2d} "
            f"th_avg={r['theta_avg']:.4f} sp_lb={r['N_over_sp_lb']:.2f} | "
            f"minrk={r['best_by_p']}, R={r['best_R']} | Hf_ub={r['frac_haemers_ub']:.4f} "
            f"| F2(r={r['crit_target_r']})={r['f2_crit_check']}"
        )

    # 2. Bukh-Cox Lexicographic Blowup C7_sq[\overline{K_2}] (98 vertices, alpha=20, target minrk <= 22)
    print("\n--- 3. Blowup C7_sq[Kbar_2] (98 vertices, alpha=20, target minrk <= 22) ---")
    A_98 = np.kron(A_c7sq, np.ones((2, 2), dtype=int))
    th_98 = 2.0 * bk.solve_lovasz_sdp_fast(A_c7sq)  # == 2 * theta(C7)^2 = 22.013831
    print(f"  C7_sq[Kbar_2] (98v): alpha=20, theta={th_98:.6f} (theta/2={th_98/2:.6f}), target minrk<=22")
    blowup_fp: Dict[str, Any] = {}
    I10 = bk.get_witness("C7_sq", False)
    I10_indices = [a * 7 + b for a, b in I10]
    anchor_98 = [2 * idx for idx in I10_indices] + [2 * idx + 1 for idx in I10_indices]  # size 20 anchor
    for p in (2, 3, 5, 7):
        res_p = {}
        for rk in (26, 24, 23, 22):
            rr = search_fp_noncirculant_als(A_98, p=p, rank=rk, n_restarts=2, n_steps=8, seed=900 + rk, anchor_I=anchor_98)
            res_p[f"r={rk}"] = {"exact": rr["exact_fit"], "sat": rr["best_sat"], "viol": rr["best_viol"]}
        blowup_fp[f"F_{p}"] = res_p
    blowup_rc: Dict[str, Any] = {}
    for cmplx in (False, True):
        key = "C" if cmplx else "R"
        blowup_rc[key] = {}
        for rk in (22, 23, 24, 25, 26):
            dr = douglas_rachford_rank_fit(A_98, rank=rk, n_restarts=3, n_iters=220, complex_mode=cmplx, seed=700 + rk)
            blowup_rc[key][f"r={rk}"] = {"valid": dr["exact_fit"], "err": round(float(dr["dr_max_err"]), 6)}
    print(f"  F_p ALS (98v): {blowup_fp}")
    print(f"  R/C DR  (98v): {blowup_rc}")

    # 3. Continuous Schatten-p quasi-norm fitting F_p(G)
    print("\n--- 4. Schatten-p Quasi-Norm Fitting F_p(G) (p = 0.1..1.0) ---")
    schatten_res: Dict[str, Any] = {}
    for gname, Ag in (("C5", A_c5), ("C7", A_c7), ("C7_compl", A_c7c), ("C5_sq", A_c5sq), ("C7_sq", A_c7sq)):
        schatten_res[gname] = {}
        line = []
        for p in (0.1, 0.25, 0.5, 0.75, 1.0):
            r_re = schatten_p_fitting_min(Ag, p, complex_mode=False, n_restarts=4 if len(Ag) <= 25 else 3)
            r_cx = schatten_p_fitting_min(Ag, p, complex_mode=True, n_restarts=3 if len(Ag) <= 25 else 2)
            schatten_res[gname][f"p={p}"] = {"R": r_re, "C": r_cx}
            line.append(f"p={p}: R={r_re['Fp_val']:.4f}(rk={r_re['rank_eff']}) C={r_cx['Fp_val']:.4f}")
        print(f"  {gname:9s}: " + " | ".join(line))

    out_path = C7_NEW_MATH / "cycle15" / "coder" / "probe_subset_haemers_and_blowup_results.json"
    out_path.write_text(
        json.dumps(
            {
                "c5_sq_subsets": c5_rows,
                "c7_sq_subsets": c7_rows,
                "c7_sq_kbar2_blowup": {
                    "theta_98": round(float(th_98), 6),
                    "F_p_als": blowup_fp,
                    "R_C_dr": blowup_rc,
                },
                "schatten_p_fitting": schatten_res,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
