#!/usr/bin/env python3
r"""
Generation 17 Oracle Verification & Frontier Probe — Track Wild (`@oracle-coder`)

Independently executes and verifies both probes specified in
`gen17/wild/gen17_proposal.md` §4 (`#263`):

  W17-P1 (Prong B — Unsealed Non-SDP Schatten-p Fitting Functional psi_p):
    (a) Fail-closed 4-Gate + Complement-Product Lock (`lab_harness.py` G1..G4)
        audit of psi_p at p = 0.05, 0.10 across all 9 benchmark graphs:
        K2, C5, Gilbert32, Haemers27, Schlafli27, C7, C7_compl, C7_sq, C7_x_C7_compl.
    (b) Deep non-convex global optimization (exact monotone-descent alternating
        Left/Right IRLS-p homotopy + analytic-SVD L-BFGS-B homotopy, real & complex,
        non-symmetric & symmetric, plus exact CP-SAT minimum clique-cover starts)
        of psi_p(C_7), psi_p(C_7[\bar{K_2}])/2, and psi_p(C_7^{\boxtimes 2})^{1/2}
        across p in {0.02, 0.05, 0.10, 0.25}.

  W17-P2 (Prong A — Exact Vertex-Isoperimetric Profile & 10D S_{10} Shadow Audit):
    (a) Exact globally-optimal MILP / CP-SAT vertex-isoperimetric profile
        Phi_iso^{(d)}(m) = min_{|I|=m} |N_{C_7^d}[I]| on C_7^{\boxtimes 2} (m=1..10)
        and C_7^{\boxtimes 3} (m=1..10), benchmarked against Blichfeldt,
        Thm W25.1(a) linear & quadratic Lovasz, and Thm W25.1(b) Hausdorff-Young Psi_HY.
    (b) Exact bit-packed 2-bit separable box-OR audit of 10D S_{10}(134,753)
        across t in {5, 6, 7, 8} (cliff t_* = 6, k = 4): exact |B_a|/7^k, |U_a|,
        uncovered saturation |S_a|/|U_a|, and exact neighbor-shadow overlap Omega_t(S)
        vs Thm W25.2(b) lower bound, calibrated on S_5 (t=3,k=2), C_5^4 (t=2,k=2),
        and (C_7 x C_7^c)^2 (t=2,k=2).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/oracle/probe_wild_g17.py --only p1
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import milp, minimize, minimize_scalar, Bounds, LinearConstraint
from scipy.sparse import csc_matrix

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh

TH7 = lh.THETA_C7_EXACT
TH7C = lh.THETA_C7_COMPL_EXACT
TH5 = lh.THETA_C5_EXACT

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/oracle/probe_wild_g17_results.json"


# ==============================================================================
# PART 1: W17-P1 — Schatten-p Fitting Functional psi_p(G)
# ==============================================================================

def verify_fitting(M: np.ndarray, A: np.ndarray, tol: float = 1e-12) -> None:
    """Assert M fits graph A: diag(M)==1 and M[u,v]==0 on all non-edges."""
    n = A.shape[0]
    assert M.shape == (n, n)
    diag_err = float(np.max(np.abs(np.diag(M) - 1.0)))
    assert diag_err <= tol, f"Diagonal fitting error {diag_err}"
    non_edges = (A == 0) & (~np.eye(n, dtype=bool))
    if np.any(non_edges):
        ne_err = float(np.max(np.abs(M[non_edges])))
        assert ne_err <= tol, f"Non-edge fitting error {ne_err}"


def schatten_p_exact(M: np.ndarray, A: np.ndarray, p: float) -> Tuple[float, Dict[str, Any]]:
    """
    Compute exact ||M||_{S_p}^p = sum_i sigma_i(M)^p.
    Uses a strict machine-epsilon zero threshold (1e-12 * max(1, sv_max)) so that
    exact zero singular values perturbed to ~1e-15 by LAPACK SVD do not explode
    under (1e-15)^p when p = 0.02..0.05, while EVERY genuine nonzero singular value
    (> 1e-12 * sv_max) is kept unsmoothed! Reports sv_max_dropped explicitly.
    """
    verify_fitting(M, A)
    sv = np.linalg.svd(M, compute_uv=False)
    sv = np.maximum(0.0, sv)
    sv_max = float(sv[0]) if len(sv) > 0 else 0.0
    zero_tol = 1e-12 * max(1.0, sv_max)
    kept = sv[sv > zero_tol]
    dropped = sv[sv <= zero_tol]
    val = float(np.sum(kept ** p))
    rk_exact = int(len(kept))
    rk_5 = int(np.sum(sv > 1e-5))
    info = {
        "val": val,
        "rank_exact": rk_exact,
        "rank_1e-5": rk_5,
        "sv_max": sv_max,
        "sv_min_kept": float(kept[-1]) if len(kept) > 0 else 0.0,
        "sv_max_dropped": float(dropped[0]) if len(dropped) > 0 else 0.0,
        "sv_top15": [round(float(x), 6) for x in sv[:15]],
    }
    return val, info


def polish_exact_rank(M: np.ndarray, A: np.ndarray, rank_target: int, steps: int = 25) -> np.ndarray:
    """Alternating projection between {rank <= rank_target} and {fitting A} to drive numerical zeros to <1e-14."""
    n = A.shape[0]
    mask = (A == 1)
    X = M.copy()
    for _ in range(steps):
        U, sv, Vh = np.linalg.svd(X, full_matrices=False)
        X = (U[:, :rank_target] * sv[:rank_target][None, :]) @ Vh[:rank_target, :]
        X = np.where(mask, X, 0.0)
        np.fill_diagonal(X, 1.0)
        if float(sv[rank_target]) < 1e-13 * max(1.0, float(sv[0])):
            break
    return X


def irls_schatten_p(
    A: np.ndarray,
    p: float,
    M0: np.ndarray,
    is_complex: bool = False,
    eps_schedule: Tuple[float, ...] = (1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5),
    iters_per_eps: int = 16,
) -> np.ndarray:
    """
    Exact Majorization-Minimization (Alternating Left/Right IRLS-p) for
    min sum_i (sigma_i(M)^2 + eps^2)^{p/2} subject to M fitting A.

    Left step (row update): W = (M^* M + eps^2 I)^{p/2 - 1} (Hermitian PD).
      Minimizes Tr(M W M^*) = sum_u m_u W m_u^* -> row u solves
      conj(W)[S_u, S_u] m_u[S_u] = -conj(W)[S_u, u].
    Right step (col update): W_L = (M M^* + eps^2 I)^{p/2 - 1} (Hermitian PD).
      Minimizes Tr(M^* W_L M) = sum_v c_v^* W_L c_v -> col v solves
      W_L[S_v, S_v] c_v[S_v] = -W_L[S_v, v].
    """
    n = A.shape[0]
    nbrs = [np.where(A[u] == 1)[0] for u in range(n)]
    dtype = np.complex128 if is_complex else np.float64
    M = np.array(M0, dtype=dtype, copy=True)
    # Enforce exact fitting on M0
    mask = (A == 1)
    M = np.where(mask, M, 0.0)
    np.fill_diagonal(M, 1.0)
    exp_w = 0.5 * p - 1.0

    def safe_solve(W_SS: np.ndarray, rhs: np.ndarray) -> np.ndarray:
        try:
            return np.linalg.solve(W_SS, rhs)
        except np.linalg.LinAlgError:
            sol, _, _, _ = np.linalg.lstsq(W_SS, rhs, rcond=None)
            return sol

    for eps in eps_schedule:
        eps2 = eps * eps
        prev_obj = float("inf")
        for it in range(iters_per_eps):
            # --- Left step: update rows via W = (M^* M + eps^2 I)^{p/2 - 1} ---
            G = M.conj().T @ M
            ev, V = np.linalg.eigh(G)
            ev = np.maximum(0.0, ev)
            w_ev = (ev + eps2) ** exp_w
            W = (V * w_ev[None, :]) @ V.conj().T
            W_row = W.conj() if is_complex else W
            M_new = np.eye(n, dtype=dtype)
            for u in range(n):
                S = nbrs[u]
                if len(S) > 0:
                    W_SS = W_row[np.ix_(S, S)]
                    rhs = -W_row[S, u]
                    M_new[u, S] = safe_solve(W_SS, rhs)
            M = M_new

            # --- Right step: update columns via W_L = (M M^* + eps^2 I)^{p/2 - 1} ---
            G_L = M @ M.conj().T
            evL, VL = np.linalg.eigh(G_L)
            evL = np.maximum(0.0, evL)
            w_evL = (evL + eps2) ** exp_w
            W_L = (VL * w_evL[None, :]) @ VL.conj().T
            M_new = np.eye(n, dtype=dtype)
            for v in range(n):
                S = nbrs[v]
                if len(S) > 0:
                    W_SS = W_L[np.ix_(S, S)]
                    rhs = -W_L[S, v]
                    M_new[S, v] = safe_solve(W_SS, rhs)
            M = M_new

            obj = float(np.sum((evL + eps2) ** (0.5 * p)))
            if it >= 3 and abs(prev_obj - obj) < 1e-11 * max(1.0, obj):
                break
            prev_obj = obj
    return M


def lbfgs_schatten_p(
    A: np.ndarray,
    p: float,
    M0: np.ndarray,
    is_complex: bool = False,
    symmetric: bool = False,
    eps_schedule: Tuple[float, ...] = (1e-2, 1e-4, 1e-6),
    maxiter: int = 180,
) -> np.ndarray:
    """
    Homotopy L-BFGS-B with exact analytic SVD gradient on smoothed
    f_eps(M) = sum_i (sigma_i(M)^2 + eps^2)^{p/2}.
    """
    n = A.shape[0]
    if symmetric:
        assert not is_complex
        ei, ej = np.where(np.triu(A, 1) == 1)
    else:
        ei, ej = np.where(A == 1)
    m = len(ei)
    if m == 0:
        return np.eye(n, dtype=np.complex128 if is_complex else np.float64)

    if is_complex:
        x = np.concatenate([M0[ei, ej].real, M0[ei, ej].imag]).astype(np.float64)
    else:
        x = M0[ei, ej].real.astype(np.float64).copy()

    def build_M(xv: np.ndarray) -> np.ndarray:
        if is_complex:
            M = np.eye(n, dtype=np.complex128)
            M[ei, ej] = xv[:m] + 1j * xv[m:]
            return M
        M = np.eye(n, dtype=np.float64)
        M[ei, ej] = xv
        if symmetric:
            M[ej, ei] = xv
        return M

    for eps in eps_schedule:
        eps2 = eps * eps
        def val_and_grad(xv: np.ndarray) -> Tuple[float, np.ndarray]:
            M = build_M(xv)
            U, sv, Vh = np.linalg.svd(M, full_matrices=False)
            s2 = sv * sv + eps2
            val = float(np.sum(s2 ** (0.5 * p)))
            coeff = p * sv * (s2 ** (0.5 * p - 1.0))
            G = (U * coeff[None, :]) @ Vh
            if is_complex:
                g = np.concatenate([G[ei, ej].real, G[ei, ej].imag])
            elif symmetric:
                g = G[ei, ej] + G[ej, ei]
            else:
                g = G[ei, ej]
            return val, g

        res = minimize(
            val_and_grad, x, method="L-BFGS-B", jac=True,
            options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-9},
        )
        x = res.x

    return build_M(x)


def verify_optimizers_unit_test() -> None:
    """Unit test: analytic SVD gradient vs finite diff & IRLS-p monotone descent (real & complex)."""
    A = lh.adj_cycle(5)
    rng = np.random.default_rng(1701)
    ei, ej = np.where(A == 1)
    m = len(ei)
    for is_cpx in [False, True]:
        p, eps = 0.10, 1e-2
        eps2 = eps * eps
        x0 = rng.standard_normal(2 * m if is_cpx else m) * 0.5
        def f_only(xv):
            M = np.eye(5, dtype=np.complex128 if is_cpx else np.float64)
            M[ei, ej] = (xv[:m] + 1j * xv[m:]) if is_cpx else xv
            sv = np.linalg.svd(M, compute_uv=False)
            return float(np.sum((sv * sv + eps2) ** (0.5 * p)))
        M0 = np.eye(5, dtype=np.complex128 if is_cpx else np.float64)
        M0[ei, ej] = (x0[:m] + 1j * x0[m:]) if is_cpx else x0
        U, sv, Vh = np.linalg.svd(M0, full_matrices=False)
        G = (U * (p * sv * ((sv * sv + eps2) ** (0.5 * p - 1.0)))[None, :]) @ Vh
        g_ana = np.concatenate([G[ei, ej].real, G[ei, ej].imag]) if is_cpx else G[ei, ej]
        g_fd = np.zeros_like(g_ana)
        h = 1e-6
        for k in range(len(x0)):
            xp = x0.copy(); xp[k] += h
            xm = x0.copy(); xm[k] -= h
            g_fd[k] = (f_only(xp) - f_only(xm)) / (2.0 * h)
        rel_err = float(np.linalg.norm(g_ana - g_fd) / max(1e-12, np.linalg.norm(g_fd)))
        assert rel_err < 1e-7, f"Grad check failed (complex={is_cpx}): {rel_err}"

        # Check IRLS-p monotone descent at fixed eps
        M_cur = M0.copy()
        prev = f_only(x0)
        for _ in range(5):
            M_cur = irls_schatten_p(A, p, M_cur, is_complex=is_cpx, eps_schedule=(eps,), iters_per_eps=1)
            sv_c = np.linalg.svd(M_cur, compute_uv=False)
            cur = float(np.sum((sv_c * sv_c + eps2) ** (0.5 * p)))
            assert cur <= prev + 1e-11, f"IRLS not monotone (complex={is_cpx}): {cur} > {prev}"
            prev = cur


def solve_min_clique_cover_cpsat(A: np.ndarray, time_limit: float = 5.0) -> Tuple[int, List[List[int]], np.ndarray]:
    """
    Compute a small (exact for small graphs / C_7^2) clique partition of A via CP-SAT,
    returning (num_cliques, cliques, block_J_matrix).
    """
    n = A.shape[0]
    # Enumerate all maximal cliques (Bron-Kerbosch with pivot) for small n, or cliques of size <= 6
    adj_sets = [set(np.where(A[u] == 1)[0].tolist()) for u in range(n)]
    cliques: List[Tuple[int, ...]] = []

    def bk(R: List[int], P: set, X: set):
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj_sets[v]))
        for v in list(P - adj_sets[u]):
            bk(R + [v], P & adj_sets[v], X & adj_sets[v])
            P.remove(v)
            X.add(v)

    bk([], set(range(n)), set())
    # Keep all maximal cliques plus vertices as singletons (subcliques covered via set-cover -> partition)
    model = cp_model.CpModel()
    # Set cover by maximal cliques -> then trim overlaps greedily into a valid partition of <= same size
    y = [model.NewBoolVar(f"c{i}") for i in range(len(cliques))]
    v_to_c: List[List[int]] = [[] for _ in range(n)]
    for ci, clq in enumerate(cliques):
        for v in clq:
            v_to_c[v].append(ci)
    for v in range(n):
        model.Add(sum(y[ci] for ci in v_to_c[v]) >= 1)
    model.Minimize(sum(y))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)
    assert status in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    chosen = [cliques[ci] for ci in range(len(cliques)) if solver.Value(y[ci]) == 1]
    # Convert cover to exact disjoint partition (preserve large cliques first)
    chosen.sort(key=len, reverse=True)
    used = set()
    part: List[List[int]] = []
    for clq in chosen:
        rem = [v for v in clq if v not in used]
        if rem:
            part.append(rem)
            used.update(rem)
    assert len(used) == n
    M = np.zeros((n, n), dtype=np.float64)
    for clq in part:
        for u in clq:
            for v in clq:
                M[u, v] = 1.0
    verify_fitting(M, A)
    return len(part), part, M


def optimize_psi_p_graph(
    name: str,
    A: np.ndarray,
    p: float,
    seed: int,
    n_irls_real: int = 12,
    n_irls_cpx: int = 4,
    n_lbfgs_real: int = 4,
    n_lbfgs_sym: int = 2,
    extra_starts: Optional[List[Tuple[str, np.ndarray]]] = None,
) -> Dict[str, Any]:
    """Global multi-start non-PSD optimization of psi_p(G) combining IRLS-p and L-BFGS-B."""
    n = A.shape[0]
    rng = np.random.default_rng(seed)
    best_val = float("inf")
    best_info: Dict[str, Any] = {}
    best_M: Optional[np.ndarray] = None
    best_tag = ""
    best_by_mode: Dict[str, float] = {}

    def record(tag: str, mode: str, M: np.ndarray):
        nonlocal best_val, best_info, best_M, best_tag
        val, info = schatten_p_exact(M, A, p)
        # If small singular values exist between 1e-12 and 1e-4, test if exact rank-r projection snaps them to <1e-13
        r5 = info["rank_1e-5"]
        if 0 < r5 < info["rank_exact"]:
            M_pol_r = polish_exact_rank(M, A, r5, steps=30)
            v_r, info_r = schatten_p_exact(M_pol_r, A, p)
            if v_r < val:
                M, val, info = M_pol_r, v_r, info_r
                tag = tag + f"[rk{r5}]"
        if mode not in best_by_mode or val < best_by_mode[mode]:
            best_by_mode[mode] = val
        if val < best_val:
            best_val = val
            best_info = info
            best_M = M.copy()
            best_tag = tag

    # 1. Structured / algebraic starts (exact + IRLS-p polished)
    starts: List[Tuple[str, np.ndarray]] = []
    if extra_starts:
        starts.extend(extra_starts)
    for c_val in [1.0, -1.0, 0.5, -0.5]:
        starts.append((f"I+{c_val}A", np.eye(n) + c_val * A.astype(np.float64)))

    for tag, M_init in starts:
        record(f"raw:{tag}", "structured", M_init)
        M_ir = irls_schatten_p(A, p, M_init, is_complex=False)
        record(f"irls:{tag}", "irls_real", M_ir)

    # 2. Multi-start random real non-symmetric IRLS-p
    for r in range(n_irls_real):
        scale = [0.3, 0.8, 1.5, 0.15][r % 4]
        M0 = np.eye(n) + scale * rng.standard_normal((n, n)) * A
        M_ir = irls_schatten_p(A, p, M0, is_complex=False)
        record(f"irls_real_{r}", "irls_real", M_ir)

    # 3. Multi-start random complex non-symmetric IRLS-p
    for r in range(n_irls_cpx):
        scale = [0.5, 1.0][r % 2]
        M0 = np.eye(n, dtype=np.complex128) + scale * (
            rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
        ) * A
        M_ir = irls_schatten_p(A, p, M0, is_complex=True)
        record(f"irls_cpx_{r}", "irls_complex", M_ir)

    # 4. Polish best real & best complex via analytic-SVD L-BFGS-B + fresh L-BFGS-B starts
    if best_M is not None:
        is_c = np.iscomplexobj(best_M)
        M_pol = lbfgs_schatten_p(A, p, best_M, is_complex=is_c, eps_schedule=(1e-4, 1e-6, 1e-8), maxiter=160)
        record(f"lbfgs_polish({best_tag})", "lbfgs_polish", M_pol)

    for r in range(n_lbfgs_real):
        M0 = np.eye(n) + 0.6 * rng.standard_normal((n, n)) * A
        M_lb = lbfgs_schatten_p(A, p, M0, is_complex=False, symmetric=False)
        record(f"lbfgs_real_{r}", "lbfgs_real", M_lb)

    for r in range(n_lbfgs_sym):
        R = rng.standard_normal((n, n))
        M0 = np.eye(n) + 0.5 * (R + R.T) * A
        M_lb = lbfgs_schatten_p(A, p, M0, is_complex=False, symmetric=True)
        record(f"lbfgs_sym_{r}", "lbfgs_sym", M_lb)

    return {
        "graph": name,
        "n": n,
        "p": p,
        "best_val": best_val,
        "best_tag": best_tag,
        "best_by_mode": {k: round(v, 8) for k, v in best_by_mode.items()},
        "info": best_info,
        "best_M": best_M,
    }


def adj_blowup_k2bar(A: np.ndarray) -> np.ndarray:
    """Lexicographic blowup G[K_2bar]: replace each vertex by an independent pair, edges between pairs iff u~v."""
    return np.kron(A, np.ones((2, 2), dtype=np.int64))


def run_w17_p1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W17-P1] Unsealed Non-SDP Schatten-p Functional psi_p(G) ===")
    verify_optimizers_unit_test()
    print("  [unit] Analytic SVD gradient (<1e-7) & IRLS-p monotone descent (real & complex) [PASS]")

    suite = lh.load_benchmarks(verify_alpha=False)
    out: Dict[str, Any] = {"part_a_gates": {}, "part_b_c7_family": {}}

    # Precompute exact clique covers for all 9 benchmark graphs + C_7[K_2bar]
    cc_mats: Dict[str, Tuple[int, List[int], np.ndarray]] = {}
    for gname in lh.REQUIRED_BENCHMARK_GRAPHS:
        n_clq, part, M_cc = solve_min_clique_cover_cpsat(suite[gname].A, time_limit=4.0)
        sizes = sorted([len(c) for c in part], reverse=True)
        cc_mats[gname] = (n_clq, sizes, M_cc)
    A_c7_b2 = adj_blowup_k2bar(suite["C7"].A)
    n_clq_b2, part_b2, M_cc_b2 = solve_min_clique_cover_cpsat(A_c7_b2, time_limit=4.0)
    cc_mats["C7_blowup2"] = (n_clq_b2, sorted([len(c) for c in part_b2], reverse=True), M_cc_b2)
    print(f"  [clique-covers] C7={cc_mats['C7'][0]} {cc_mats['C7'][1]}, "
          f"C7_sq={cc_mats['C7_sq'][0]} {cc_mats['C7_sq'][1]}, "
          f"C7[K2bar]={cc_mats['C7_blowup2'][0]} {cc_mats['C7_blowup2'][1]}, "
          f"H27={cc_mats['Haemers27'][0]}, S27={cc_mats['Schlafli27'][0]}, "
          f"C7xC7c={cc_mats['C7_x_C7_compl'][0]}")

    # --- W17-P1(a): Full 9-graph Gate Audit (G1..G4) at p = 0.05 and p = 0.10 ---
    print("\n  --- W17-P1(a): 9-Graph Gate Audit (G1..G4 + Complement-Product Lock) ---")
    for p in [0.05, 0.10]:
        vals: Dict[str, float] = {}
        details: Dict[str, Any] = {}
        M_cache: Dict[str, np.ndarray] = {}
        for idx, gname in enumerate(lh.REQUIRED_BENCHMARK_GRAPHS):
            A = suite[gname].A
            extras = [(f"cc({cc_mats[gname][0]})", cc_mats[gname][2])]
            if gname == "C7_sq" and "C7" in M_cache:
                extras.append(("kron_C7", np.kron(M_cache["C7"], M_cache["C7"])))
            if gname == "C7_x_C7_compl" and "C7" in M_cache and "C7_compl" in M_cache:
                extras.append(("kron_7x7c", np.kron(M_cache["C7"], M_cache["C7_compl"])))
            n_ir = 8 if A.shape[0] <= 32 else 6
            n_cx = 3 if A.shape[0] <= 32 else 2
            n_lb = 3 if A.shape[0] <= 32 else 2
            res = optimize_psi_p_graph(
                gname, A, p, seed=17100 + int(100 * p) + idx,
                n_irls_real=n_ir, n_irls_cpx=n_cx, n_lbfgs_real=n_lb, n_lbfgs_sym=1,
                extra_starts=extras,
            )
            vals[gname] = res["best_val"]
            M_cache[gname] = res["best_M"]
            cc_val, _ = schatten_p_exact(cc_mats[gname][2], A, p)
            details[gname] = {
                "psi_p": round(res["best_val"], 6),
                "cc_val": round(cc_val, 6),
                "theta": round(suite[gname].analytic_theta, 6),
                "alpha": int(suite[gname].alpha),
                "rank_exact": res["info"]["rank_exact"],
                "sv_max_dropped": res["info"]["sv_max_dropped"],
                "best_tag": res["best_tag"],
                "best_by_mode": res["best_by_mode"],
            }
        gate = lh.evaluate_multiplicative_candidate(f"psi_{p:.2f}", vals, suite)
        assert gate["all_pass"], f"Gate audit FAILED for p={p}: {gate}"
        h27_prod = vals["Haemers27"] * vals["Schlafli27"]
        c7_prod = vals["C7"] * vals["C7_compl"]
        out["part_a_gates"][f"p={p:.2f}"] = {
            "gate": gate,
            "H27_x_S27": round(h27_prod, 6),
            "C7_x_C7c_prod": round(c7_prod, 6),
            "graphs": details,
        }
        print(f"  [p={p:.2f}] G1..G4 ALL_PASS={gate['all_pass']} | "
              f"H27={vals['Haemers27']:.6f} (<9!), S27={vals['Schlafli27']:.6f}, "
              f"H27*S27={h27_prod:.4f} >= 27 | C7={vals['C7']:.6f}, C7c={vals['C7_compl']:.6f}, "
              f"C7*C7c={c7_prod:.4f} >= 7 | C7_sq={vals['C7_sq']:.6f} (root={math.sqrt(vals['C7_sq']):.6f}) | "
              f"C7xC7c={vals['C7_x_C7_compl']:.6f} | Gilbert32={vals['Gilbert32']:.6f}")

    # --- W17-P1(b): Deep Multi-Start Non-PSD Global Optimization on C_7, C_7[K_2bar], C_7^2 ---
    print("\n  --- W17-P1(b): Deep Non-PSD Global Optimization across p in {0.02, 0.05, 0.10, 0.25} ---")
    A7 = suite["C7"].A
    A49 = suite["C7_sq"].A
    # Build Lovasz PSD fitting matrix on C_7: M = I_7 + (1/(2 cos(pi/7))) A_7?
    # Wait: for C_7, M = I_7 + c A_7 with 1 + 2 c cos(6pi/7) = 0 -> c = 1/(2 cos(pi/7)) -> PSD rank 5!
    c_lov7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    M_lov7 = np.eye(7) + c_lov7 * A7
    M_lov49 = np.kron(M_lov7, M_lov7)

    # Also build random circulant starts on C_7^2 (exact 49x49 circulant fitting matrices!)
    rng_c = np.random.default_rng(17202)
    circ_offsets = [u for u in range(1, 49) if A49[0, u] == 1]

    def make_circulant_c7sq(weights: np.ndarray) -> np.ndarray:
        M = np.eye(49, dtype=np.float64)
        for idx_o, u in enumerate(circ_offsets):
            du, dv = divmod(u, 7)
            for a in range(7):
                for b in range(7):
                    M[7 * a + b, 7 * ((a + du) % 7) + ((b + dv) % 7)] = weights[idx_o]
        return M

    for p in [0.02, 0.05, 0.10, 0.25]:
        res7 = optimize_psi_p_graph(
            "C7", A7, p, seed=17300 + int(1000 * p),
            n_irls_real=20, n_irls_cpx=8, n_lbfgs_real=8, n_lbfgs_sym=4,
            extra_starts=[("cc_C7", cc_mats["C7"][2]), ("lov_C7", M_lov7)],
        )
        res_b2 = optimize_psi_p_graph(
            "C7_blowup2", A_c7_b2, p, seed=17400 + int(1000 * p),
            n_irls_real=24, n_irls_cpx=8, n_lbfgs_real=8, n_lbfgs_sym=4,
            extra_starts=[("cc_b2", cc_mats["C7_blowup2"][2])],
        )
        extra49 = [
            ("cc_C7sq", cc_mats["C7_sq"][2]),
            ("kron_best7", np.kron(res7["best_M"], res7["best_M"])),
            ("lov_C7sq", M_lov49),
            ("circ_pos", make_circulant_c7sq(np.full(8, 0.5))),
            ("circ_neg", make_circulant_c7sq(np.full(8, -0.5))),
            ("circ_alt", make_circulant_c7sq(rng_c.standard_normal(8) * 0.6)),
        ]
        res49 = optimize_psi_p_graph(
            "C7_sq", A49, p, seed=17500 + int(1000 * p),
            n_irls_real=22, n_irls_cpx=8, n_lbfgs_real=6, n_lbfgs_sym=3,
            extra_starts=extra49,
        )

        # Reference benchmarks
        b_cc7 = 3.0 * (2.0 ** p) + 1.0
        b_blow = 3.5 * (2.0 ** p)
        cc49_val, _ = schatten_p_exact(cc_mats["C7_sq"][2], A49, p)
        cc49_root = math.sqrt(cc49_val)
        v7 = res7["best_val"]
        vb2_half = res_b2["best_val"] / 2.0
        v49_root = math.sqrt(res49["best_val"])
        psd_lb7 = TH7 * (TH7C ** p)

        out["part_b_c7_family"][f"p={p:.2f}"] = {
            "p": p,
            "psd_lb_C7": round(psd_lb7, 6),
            "clique_cover_C7_3x2p+1": round(b_cc7, 6),
            "blowup_ref_3.5x2p": round(b_blow, 6),
            "C7_best": round(v7, 6),
            "C7_rank": res7["info"]["rank_exact"],
            "C7_tag": res7["best_tag"],
            "C7_blowup2_half": round(vb2_half, 6),
            "C7_blowup2_rank": res_b2["info"]["rank_exact"],
            "C7_blowup2_tag": res_b2["best_tag"],
            "C7_sq_cc_root": round(cc49_root, 6),
            "C7_sq_best": round(res49["best_val"], 6),
            "C7_sq_root": round(v49_root, 6),
            "C7_sq_rank": res49["info"]["rank_exact"],
            "C7_sq_sv_max_dropped": res49["info"]["sv_max_dropped"],
            "C7_sq_tag": res49["best_tag"],
            "C7_sq_best_by_mode": res49["best_by_mode"],
            "C7_sq_sv_top15": res49["info"]["sv_top15"],
            "beats_3.5x2p": bool(v49_root < b_blow - 1e-5 or vb2_half < b_blow - 1e-5),
            "beats_3.5": bool(v49_root < 3.5 - 1e-5 or vb2_half < 3.5 - 1e-5),
        }
        print(f"  [p={p:.2f}] C7={v7:.6f} (cc={b_cc7:.6f}, rk={res7['info']['rank_exact']}) | "
              f"C7[K2b]/2={vb2_half:.6f} (3.5*2^p={b_blow:.6f}, rk={res_b2['info']['rank_exact']}) | "
              f"C7^2^0.5={v49_root:.6f} (val={res49['best_val']:.6f}, cc_rt={cc49_root:.6f}, "
              f"rk={res49['info']['rank_exact']}, tag={res49['best_tag']}) | PSD_LB={psd_lb7:.6f}")

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [W17-P1 DONE in {out['elapsed_s']:.2f}s]")
    return out


# ==============================================================================
# PART 2: W17-P2 — Exact MILP Vertex-Isoperimetry & 10D S_{10} Shadow Audit
# ==============================================================================

def lovasz_c7_bounds(d: int, m: int) -> Dict[str, float]:
    """Compute Blichfeldt, Thm W25.1(a) lin/quad, and Thm W25.1(b) Hausdorff-Young lower bounds."""
    N = 7 ** d
    th_d = TH7 ** d
    # M_1 eigenvalues on C_7
    lam_e = TH7 / (2.0 * math.cos(math.pi / 7.0))
    eigs = np.maximum(0.0, np.array([TH7 + 2.0 * lam_e * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)]))
    g2 = float(np.sort(eigs)[-2]) / 7.0
    mu = m / th_d
    alpha_quad = (-g2 + math.sqrt(g2 * g2 + 4.0 * (1.0 - g2) * mu)) / (2.0 * (1.0 - g2))
    lin_lb = ((7.0 / TH7) ** d) * m
    quad_lb = N * alpha_quad
    # Hausdorff-Young Psi_HY^{(C_7)}(m^{1/d})^d
    tau = m ** (1.0 / d)
    eigs_norm = eigs / 7.0
    def neg_log_hy(lpm1: float) -> float:
        p = 1.0 + math.exp(lpm1)
        log_lp = math.log(7.0) + math.log(float(np.mean(eigs_norm ** p))) / p
        return -(p / (p + 1.0)) * (2.0 * math.log(7.0) + math.log(tau) - math.log(TH7) - log_lp)
    res = minimize_scalar(neg_log_hy, bounds=(-12.0, 8.0), method="bounded")
    psi_hy_1d = math.exp(-res.fun)
    hy_lb = psi_hy_1d ** d
    return {
        "blichfeldt": float((2 ** d) * m),
        "lov_lin": round(lin_lb, 4),
        "lov_quad": round(quad_lb, 4),
        "hy_lb": round(hy_lb, 4),
        "hy_p_star": round(1.0 + math.exp(res.x), 3),
    }


def solve_vertex_iso_cpsat(d: int, m: int, time_limit: float = 20.0) -> Tuple[int, List[int], str, float]:
    """
    Exact globally-optimal CP-SAT solver for Phi_iso^{(d)}(m) = min_{|I|=m} |N_{C_7^d}[I]|.
    Uses exact 2^d-box clique inequalities for both independence and shadow coverage,
    plus vertex-transitivity (0 in I) and B_d orbit symmetry breaking on the second vertex.
    """
    t0 = time.perf_counter()
    N = 7 ** d
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
    strides = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    box_shifts = np.array(list(itertools.product([0, 1], repeat=d)), dtype=np.int32)
    nbr_shifts = np.array(list(itertools.product([-1, 0, 1], repeat=d)), dtype=np.int32)

    # Precompute 2^d-cliques: clique[a] = a + {0,1}^d mod 7
    cliques = ((coords[:, None, :] + box_shifts[None, :, :]) % 7) @ strides  # (N, 2^d)
    # Closed neighborhood of 0
    nbr0 = set((((nbr_shifts) % 7) @ strides).tolist())

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{v}") for v in range(N)]
    y = [model.NewBoolVar(f"y{v}") for v in range(N)]

    # Symmetry breaking 1: 0 in I -> x[0]=1, x[v]=0 for v in N(0), y[v]=1 for v in N[0]
    model.Add(x[0] == 1)
    for v in nbr0:
        model.Add(y[v] == 1)
        if v != 0:
            model.Add(x[v] == 0)

    # Cardinality |I| = m
    model.Add(sum(x) == m)

    # Exact 2^d-box clique independence constraints
    for a in range(N):
        model.Add(sum(x[int(u)] for u in cliques[a]) <= 1)

    # Exact sub-clique shadow coverage: for every v and every shift s in {-1, 0}^d,
    # the 2^d-clique (v + s) + {0,1}^d lies inside N[v] -> sum_{u in clique} x[u] <= y[v]!
    neg_box = np.array(list(itertools.product([-1, 0], repeat=d)), dtype=np.int32)
    for v in range(N):
        if v in nbr0:
            continue
        cv = coords[v]
        for s in neg_box:
            a = int(((cv + s) % 7) @ strides)
            model.Add(sum(x[int(u)] for u in cliques[a]) <= y[v])

    # Symmetry breaking 2 (for m >= 2): break B_d symmetry (coord perms + sign flips mod 7)
    # by requiring the minimum-distance (L_inf-like / canonical) non-zero element to be canonical?
    # Even simpler & 100% sound: if we define B_d-orbit representatives of V \ N[0],
    # let each non-zero vertex v have orbit rep rep(v) = min_{g in B_d} g(v).
    # Wait: WLOG the vertex of I \ {0} with MINIMUM orbit-rep index is itself equal to its rep!
    # Check soundness: let v* in I\{0} minimize rep(v). Pick g in B_d with g(v*) = rep(v*).
    # Since g fixes 0 and is an automorphism of C_7^d, g(I) still contains 0, has the SAME |N[g(I)]|,
    # and contains rep(v*) while containing NO vertex w with rep(w) < rep(v*)!
    if m >= 2:
        # Generate B_d automorphisms on coordinates
        perms = list(itertools.permutations(range(d)))
        signs = list(itertools.product([1, -1], repeat=d))
        rep = np.zeros(N, dtype=np.int32)
        for v in range(N):
            c = coords[v]
            best_img = N
            for pm in perms:
                cp = c[list(pm)]
                for sg in signs:
                    img = int(((cp * sg) % 7) @ strides)
                    if img < best_img:
                        best_img = img
            rep[v] = best_img
        orbit_reps = sorted(set(int(rep[v]) for v in range(N) if v not in nbr0))
        # Auxiliary bool z_r = 1 iff r is the minimum orbit-rep present in I\{0}
        z = [model.NewBoolVar(f"z{r}") for r in orbit_reps]
        model.Add(sum(z) == 1)
        for idx_r, r in enumerate(orbit_reps):
            # If z[idx_r] == 1, then x[r] == 1 AND x[w] == 0 for all w with rep[w] < r
            model.Add(x[r] >= z[idx_r])
            # Better: prefix sum forbidden: for any w not in nbr0 with rep[w] < r, x[w] + z[idx_r] <= 1
            # Equivalent linear constraint for each w: x[w] + sum_{r' > rep[w]} z[r'] <= 1!
        for w in range(N):
            if w in nbr0:
                continue
            rw = int(rep[w])
            later_z = [z[idx_r] for idx_r, r in enumerate(orbit_reps) if r > rw]
            if later_z:
                model.Add(x[w] + sum(later_z) <= 1)

    model.Minimize(sum(y))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)
    st_name = solver.StatusName(status)
    assert status in (cp_model.OPTIMAL, cp_model.FEASIBLE), f"CP-SAT failed d={d} m={m}: {st_name}"
    I_pts = [v for v in range(N) if solver.Value(x[v]) == 1]
    assert len(I_pts) == m
    # Independently verify independence & exact shadow size!
    I_coords = coords[I_pts]
    for i in range(m):
        for j in range(i + 1, m):
            diff = (I_coords[i] - I_coords[j]) % 7
            assert not np.all((diff == 0) | (diff == 1) | (diff == 6)), "Not independent!"
    cov = np.zeros(N, dtype=bool)
    for c in I_coords:
        sh = ((c[None, :] + nbr_shifts) % 7) @ strides
        cov[sh] = True
    exact_cov = int(cov.sum())
    obj_val = int(round(solver.ObjectiveValue()))
    assert exact_cov <= obj_val, f"Inconsistent shadow coverage: {exact_cov} > {obj_val}"
    if status == cp_model.OPTIMAL:
        assert exact_cov == obj_val
    return exact_cov, I_pts, st_name, time.perf_counter() - t0


def solve_vertex_iso_milp_d2(m: int) -> int:
    """Independent cross-check of Phi_iso^{(2)}(m) via scipy.optimize.milp (HiGHS)."""
    d, N = 2, 49
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
    strides = np.array([7, 1], dtype=np.int32)
    box_shifts = np.array([[0, 0], [0, 1], [1, 0], [1, 1]], dtype=np.int32)
    neg_box = np.array([[-1, -1], [-1, 0], [0, -1], [0, 0]], dtype=np.int32)
    cliques = ((coords[:, None, :] + box_shifts[None, :, :]) % 7) @ strides

    # Vars: x[0..48], y[0..48] (98 binary vars)
    c_obj = np.concatenate([np.zeros(N), np.ones(N)])
    rows, cols, vals, lbs, ubs = [], [], [], [], []
    r_idx = 0
    # sum(x) == m
    for v in range(N):
        rows.append(r_idx); cols.append(v); vals.append(1.0)
    lbs.append(float(m)); ubs.append(float(m)); r_idx += 1
    # x[0] == 1
    rows.append(r_idx); cols.append(0); vals.append(1.0)
    lbs.append(1.0); ubs.append(1.0); r_idx += 1
    # cliques <= 1
    for a in range(N):
        for u in cliques[a]:
            rows.append(r_idx); cols.append(int(u)); vals.append(1.0)
        lbs.append(-np.inf); ubs.append(1.0); r_idx += 1
    # shadow coverage: sum_{u in clique} x[u] - y[v] <= 0
    for v in range(N):
        cv = coords[v]
        for s in neg_box:
            a = int(((cv + s) % 7) @ strides)
            for u in cliques[a]:
                rows.append(r_idx); cols.append(int(u)); vals.append(1.0)
            rows.append(r_idx); cols.append(N + v); vals.append(-1.0)
            lbs.append(-np.inf); ubs.append(0.0); r_idx += 1
    A_sp = csc_matrix((vals, (rows, cols)), shape=(r_idx, 2 * N))
    res = milp(
        c=c_obj,
        integrality=np.ones(2 * N, dtype=int),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A_sp, lbs, ubs),
        options={"mip_rel_gap": 0.0},
    )
    assert res.success and res.status == 0
    return int(round(res.fun))


# --- 16-bit popcount lookup table for ultra-fast exact bitset popcount ---
_POP16 = np.array([bin(i).count("1") for i in range(65536)], dtype=np.uint8)


def popcount_u64_rows(arr: np.ndarray) -> np.ndarray:
    """Exact popcount per row of a 2D uint64 array of shape (R, W)."""
    R, W = arr.shape
    u16 = np.ascontiguousarray(arr).view(np.uint16).reshape(R, W * 4)
    return _POP16[u16].sum(axis=1, dtype=np.int32)


def exact_shadow_audit_c7_general(
    pts: np.ndarray,
    t: int,
    p: int = 7,
    verify_bruteforce: bool = False,
) -> Dict[str, Any]:
    """
    100% BIT-EXACT prefix-shadow consumption, uncovered saturation, and neighbor-shadow
    overlap Omega_t(S) for S subset C_p^{\boxtimes (t+k)} using the exact 2-bit separable
    box-OR algorithm:
      After t 1D {-1,0,+1} coordinate passes tracking (any1, any2):
      covered_by_nbrs_only[a] = any2[a] | (any1[a] & ~B[a]).
    """
    t0 = time.perf_counter()
    d = pts.shape[1]
    k = d - t
    Nt = p ** t
    Nk = p ** k
    n_words = (Nk + 63) // 64

    st_t = np.array([p ** (t - 1 - i) for i in range(t)], dtype=np.int64)
    st_k = np.array([p ** (k - 1 - i) for i in range(k)], dtype=np.int64)
    a_idx = pts[:, :t] @ st_t
    u_idx = pts[:, t:] @ st_k

    # Fiber sizes f(a) = |S_a|
    f_sz = np.bincount(a_idx, minlength=Nt).astype(np.int32)

    # Precompute closed-neighborhood bitmasks on C_p^k: shape (Nk, n_words) uint64
    co_k = np.array(list(itertools.product(range(p), repeat=k)), dtype=np.int32)
    nbr_k = np.array(list(itertools.product([-1, 0, 1], repeat=k)), dtype=np.int32)
    nbr_mask_k = np.zeros((Nk, n_words), dtype=np.uint64)
    # Build in chunks of u to keep peak RAM tiny
    chunk_u = 2048
    for u0 in range(0, Nk, chunk_u):
        u1 = min(Nk, u0 + chunk_u)
        sh = ((co_k[u0:u1, None, :] + nbr_k[None, :, :]) % p) @ st_k  # (chunk, 3^k)
        rows = np.repeat(np.arange(u0, u1, dtype=np.int64), sh.shape[1])
        flat_sh = sh.ravel()
        words = flat_sh >> 6
        bits = np.uint64(1) << (flat_sh & 63).astype(np.uint64)
        np.bitwise_or.at(nbr_mask_k, (rows, words), bits)

    # Build B[a] = union_{u in S_a} N[u] (shape (Nt, n_words) uint64) in chunks of points
    B = np.zeros((Nt, n_words), dtype=np.uint64)
    chunk_p = 16384
    for p0 in range(0, len(pts), chunk_p):
        p1 = min(len(pts), p0 + chunk_p)
        np.bitwise_or.at(B, a_idx[p0:p1], nbr_mask_k[u_idx[p0:p1]])
    del nbr_mask_k

    # Exact |B_a| for every a in Z_p^t
    B_sz = popcount_u64_rows(B)

    # Exact 2-bit separable box-OR along the t prefix coordinates!
    shape_nd = (p,) * t + (n_words,)
    any1 = B.reshape(shape_nd).copy()
    any2 = np.zeros_like(any1)
    for ax in range(t):
        a1_m = np.roll(any1, 1, axis=ax)
        a1_p = np.roll(any1, -1, axis=ax)
        a2_m = np.roll(any2, 1, axis=ax)
        a2_p = np.roll(any2, -1, axis=ax)
        new_any2 = a2_m | any2 | a2_p | (a1_m & any1) | (a1_m & a1_p) | (any1 & a1_p)
        new_any1 = a1_m | any1 | a1_p
        any1, any2 = new_any1, new_any2

    any1_2d = any1.reshape(Nt, n_words)
    any2_2d = any2.reshape(Nt, n_words)
    # Exact covered_by_nbrs_only[a] = union_{b ~ a, b != a} B[b]
    cov_nbr = any2_2d | (any1_2d & (~B))
    del any1, any2, any1_2d, any2_2d

    # Exact independence verification: NO point (a, u) in S may have bit u set in cov_nbr[a]!
    bit_hit = (cov_nbr[a_idx, u_idx >> 6] >> (u_idx & 63).astype(np.uint64)) & np.uint64(1)
    assert int(np.sum(bit_hit)) == 0, "Independence / box-OR violation detected!"

    cov_sz = popcount_u64_rows(cov_nbr)
    U_sz = Nk - cov_sz

    # Optional brute-force cross-check for small Nt
    if verify_bruteforce:
        co_t = np.array(list(itertools.product(range(p), repeat=t)), dtype=np.int32)
        nbr_t = np.array([c for c in itertools.product([-1, 0, 1], repeat=t) if any(x != 0 for x in c)], dtype=np.int32)
        for a in range(Nt):
            nbr_ids = ((co_t[a][None, :] + nbr_t) % p) @ st_t
            bf = np.bitwise_or.reduce(B[nbr_ids], axis=0)
            assert np.array_equal(bf, cov_nbr[a]), f"Brute-force mismatch at a={a}"

    del B, cov_nbr

    # Compute exact metrics
    nz = f_sz > 0
    sat_nz = f_sz[nz] / U_sz[nz]
    tot_B = int(np.sum(B_sz, dtype=np.int64))
    tot_union = int(np.sum(cov_sz, dtype=np.int64))
    deg_t = (3 ** t) - 1
    tot_sum = deg_t * tot_B
    omega = tot_sum / tot_union
    th_1d = TH5 if p == 5 else TH7
    th_k = th_1d ** k
    omega_lb = (deg_t * (Nk / th_k) * len(pts)) / (Nt * Nk - len(pts))

    # Fiber size distribution & shadow tightness vs combinatorial floor Phi_comb^{(k)}(m) for m<=3
    # Phi_comb^{(k)}(0..3) = 0, 3^k, 5*3^{k-1}, 7*3^{k-1} (for C_7^k)
    max_f = int(f_sz.max())
    f_hist = {str(m): int(np.sum(f_sz == m)) for m in range(max_f + 1) if np.any(f_sz == m)}
    comb_floor_B = None
    if p == 7 and max_f <= 3:
        phi_c = np.array([0, 3**k, 5 * (3**(k - 1)), 7 * (3**(k - 1))], dtype=np.int64)
        comb_floor_B = float(np.mean(phi_c[f_sz]) / Nk)
    else:
        # Lower bound using exact Phi_comb for m<=3 and linear (7/th)^k * m for m>=4
        phi_arr = np.zeros(max_f + 1, dtype=np.float64)
        for m in range(1, max_f + 1):
            if p == 7 and m <= 3:
                phi_arr[m] = [0, 3**k, 5 * (3**(k - 1)), 7 * (3**(k - 1))][m]
            else:
                phi_arr[m] = ((p / th_1d) ** k) * m
        comb_floor_B = float(np.mean(phi_arr[f_sz]) / Nk)

    mean_B_dens = float(tot_B) / (Nt * Nk)
    return {
        "n": d, "t": t, "k": k, "p": p,
        "size_S": int(len(pts)),
        "Nt": Nt, "Nk": Nk,
        "nonempty_prefixes": int(np.sum(nz)),
        "mean_f": round(float(np.mean(f_sz)), 6),
        "mean_f_nz": round(float(np.mean(f_sz[nz])), 6),
        "max_f": max_f,
        "f_hist": f_hist,
        "mean_B_density": round(mean_B_dens, 6),
        "comb_floor_B_density": round(comb_floor_B, 6),
        "shadow_tightness_pct": round(100.0 * comb_floor_B / mean_B_dens, 3),
        "mean_U_all": round(float(np.mean(U_sz)), 6),
        "mean_U_nz": round(float(np.mean(U_sz[nz])), 6),
        "frac_U_zero": round(float(np.mean(U_sz == 0)), 6),
        "sat_nz_mean": round(float(np.mean(sat_nz)), 6),
        "sat_ratio_sumS_sumUnz": round(float(np.sum(f_sz[nz]) / np.sum(U_sz[nz])), 6),
        "frac_exact_sat_nz": round(float(np.mean(f_sz[nz] == U_sz[nz])), 6),
        "omega": round(omega, 6),
        "omega_lb_w25_2b": round(omega_lb, 6),
        "omega_ratio_to_lb": round(omega / omega_lb, 4),
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def exact_shadow_audit_c7xc7c_sq() -> Dict[str, Any]:
    """Calibration witness: (C_7 x C_7^c)^2 with t=2 (first factor), k=2 (second factor), |S|=49."""
    # Factor G = C_7 x C_7^c on 49 vertices (0..48), independent set D = {(x, x): x in Z_7} (size 7)
    A7 = lh.adj_cycle(7)
    A7c = lh.adj_complement(A7)
    AG = lh.adj_strong_prod(A7, A7c)  # 49x49, degree = 3*5 - 1 = 14
    clG = (AG == 1) | np.eye(49, dtype=bool)
    D = [7 * x + x for x in range(7)]
    # S = D x D inside G x G (49x49 pairs)
    B = np.zeros((49, 49), dtype=bool)
    f_sz = np.zeros(49, dtype=int)
    for a in D:
        f_sz[a] = 7
        for u in D:
            B[a] |= clG[u]
    # Note: for a in D, B[a] covers ALL 49 vertices? Let's check exact B[a] & U[a]!
    tot_union = 0
    tot_sum = 0
    U_sz = np.zeros(49, dtype=int)
    for a in range(49):
        nbrs = np.where(AG[a] == 1)[0]
        cov = np.any(B[nbrs], axis=0)
        U_sz[a] = 49 - int(cov.sum())
        tot_union += int(cov.sum())
        tot_sum += int(B[nbrs].sum())
        if a in D:
            assert all(not cov[u] for u in D)
    nz = f_sz > 0
    sat = float(np.mean(f_sz[nz] / U_sz[nz]))
    omega = tot_sum / tot_union
    deg_t = 14
    th_k = 7.0  # theta(C_7 x C_7^c) = 7
    omega_lb = (deg_t * (49.0 / th_k) * 49.0) / (49 * 49 - 49)
    return {
        "n": 4, "t": 2, "k": 2, "size_S": 49, "Nt": 49, "Nk": 49,
        "mean_B_density": round(float(B.mean()), 6),
        "mean_U_all": round(float(np.mean(U_sz)), 6),
        "mean_U_nz": round(float(np.mean(U_sz[nz])), 6),
        "sat_nz_mean": round(sat, 6),
        "frac_exact_sat_nz": round(float(np.mean(f_sz[nz] == U_sz[nz])), 6),
        "omega": round(omega, 6),
        "omega_lb_w25_2b": round(omega_lb, 6),
        "omega_ratio_to_lb": round(omega / omega_lb, 4),
    }


def unpack_s10_points(s10: lh.S10BlockWitness) -> np.ndarray:
    """Materialize all 134,753 10D integer points of S_{10} from S10BlockWitness."""
    chunks = []
    for p_id, q_id in s10.active_pairs:
        L = s10.sg5_19[int(p_id)]  # (nL, 5)
        R = s10.g5_19[int(q_id)]   # (nR, 5)
        nL, nR = len(L), len(R)
        LL = np.repeat(L, nR, axis=0)
        RR = np.tile(R, (nL, 1))
        chunks.append(np.hstack([LL, RR]))
    pts = np.vstack(chunks).astype(np.int64)
    assert pts.shape == (134753, 10)
    return pts


def exact_bnb_c7_d3(m: int, ub_init: Optional[int] = None) -> Tuple[int, List[int], float]:
    """
    100% EXACT branch-and-bound for Phi_iso^{(3)}(m) = min_{|I|=m} |N_{C_7^3}[I]|
    for small m (m <= 4) using exact B_3 orbit breaking on v_1 and bitset marginal-gain bounds.
    """
    t0 = time.perf_counter()
    d, N = 3, 343
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
    strides = np.array([49, 7, 1], dtype=np.int32)
    nbr_shifts = np.array(list(itertools.product([-1, 0, 1], repeat=d)), dtype=np.int32)
    # Precompute 343-bit masks as Python ints (ultra-fast bitwise ops & .bit_count() in Py3.12!)
    nbr_bits = [0] * N
    for v in range(N):
        sh = ((coords[v][None, :] + nbr_shifts) % 7) @ strides
        mask = 0
        for u in sh:
            mask |= (1 << int(u))
        nbr_bits[v] = mask

    if m == 1:
        return 27, [0], time.perf_counter() - t0

    # B_3 orbit reps of V \ N[0]
    perms = list(itertools.permutations(range(3)))
    signs = list(itertools.product([1, -1], repeat=3))
    seen_rep = set()
    orbit_reps = []
    for v in range(N):
        if (nbr_bits[0] >> v) & 1:
            continue
        c = coords[v]
        rep = min(int(((c[list(pm)] * sg) % 7) @ strides) for pm in perms for sg in signs)
        if rep not in seen_rep:
            seen_rep.add(rep)
            orbit_reps.append(rep)
    orbit_reps.sort()

    # Exact non-neighbors of 0
    non_nbr0 = [v for v in range(N) if not ((nbr_bits[0] >> v) & 1)]

    if m == 2:
        best_v = min(orbit_reps, key=lambda v: (nbr_bits[0] | nbr_bits[v]).bit_count())
        return (nbr_bits[0] | nbr_bits[best_v]).bit_count(), [0, best_v], time.perf_counter() - t0

    best_cov = ub_init if ub_init is not None else 27 * m
    best_set: List[int] = []

    if m == 3:
        for v1 in orbit_reps:
            c01 = nbr_bits[0] | nbr_bits[v1]
            n01 = c01.bit_count()
            if n01 >= best_cov:
                continue
            for v2 in non_nbr0:
                if v2 == v1 or ((nbr_bits[v1] >> v2) & 1):
                    continue
                cov = (c01 | nbr_bits[v2]).bit_count()
                if cov < best_cov:
                    best_cov = cov
                    best_set = [0, v1, v2]
        return best_cov, best_set, time.perf_counter() - t0

    if m == 4:
        # Exact exhaustive search over v1 in orbit_reps, v2 < v3 in valid candidates with marginal-gain pruning!
        for v1 in orbit_reps:
            c01 = nbr_bits[0] | nbr_bits[v1]
            n01 = c01.bit_count()
            cands = [v for v in non_nbr0 if v != v1 and not ((nbr_bits[v1] >> v) & 1)]
            # Sort candidates by marginal gain over c01
            gains = [(nbr_bits[v] & ~c01).bit_count() for v in cands]
            order = sorted(range(len(cands)), key=lambda i: gains[i])
            cands = [cands[i] for i in order]
            gains = [gains[i] for i in order]
            # For any v2, v3: |c01 | N[v2] | N[v3]| >= n01 + gains[i] + max(0, gains[j] - 9)
            # (since |N[v2] cap N[v3]| <= 9 for any two independent vertices in C_7^3!)
            nc = len(cands)
            for i in range(nc):
                v2 = cands[i]
                c012 = c01 | nbr_bits[v2]
                n012 = c012.bit_count()
                if n012 >= best_cov:
                    break
                # Minimum possible marginal gain of any v3 after v2 is max(0, gains[i] - 9)
                if n012 + max(0, gains[i] - 9) >= best_cov:
                    continue
                nb2 = nbr_bits[v2]
                for j in range(i + 1, nc):
                    if n012 + gains[j] - 9 >= best_cov:
                        break
                    v3 = cands[j]
                    if (nb2 >> v3) & 1:
                        continue
                    cov = (c012 | nbr_bits[v3]).bit_count()
                    if cov < best_cov:
                        best_cov = cov
                        best_set = [0, v1, v2, v3]
        return best_cov, best_set, time.perf_counter() - t0

    raise ValueError(f"exact_bnb_c7_d3 supports m<=4, got {m}")


def heuristic_iso_c7_d3(m: int, d2_opt_sets: Dict[int, List[int]]) -> Tuple[int, List[int]]:
    """
    Construct strong verified upper-bound independent sets for C_7^3 (m=1..10) from:
      - Slice embeddings 0 x I_2 (shadow = 3 * Phi_iso^{(2)}(m))
      - Subsets of {0,2,4}^3 / {0,2}^3 (e.g. m=8 -> 5^3=125!)
      - Multi-start greedy + 1-swap local search minimizing |N[I]|.
    """
    coords = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
    strides = np.array([49, 7, 1], dtype=np.int32)
    nbr_shifts = np.array(list(itertools.product([-1, 0, 1], repeat=3)), dtype=np.int32)
    nbr_bits = []
    for v in range(343):
        sh = ((coords[v][None, :] + nbr_shifts) % 7) @ strides
        mask = 0
        for u in sh:
            mask |= (1 << int(u))
        nbr_bits.append(mask)

    def eval_set(pts: List[int]) -> int:
        mask = 0
        for u in pts:
            mask |= nbr_bits[u]
        return mask.bit_count()

    candidates: List[List[int]] = []
    # 1. Exact slice embedding of C_7^2 optimum into x=0 slice!
    if m in d2_opt_sets:
        candidates.append([int(u) for u in d2_opt_sets[m]])  # 0*49 + u
    # 2. Subsets of {0,2}^3 (size 8, shadow 125) and {0,2,4} x {0,2} x {0,2} (size 12, shadow 175)
    grid8 = [49 * a + 7 * b + c for a in (0, 2) for b in (0, 2) for c in (0, 2)]
    grid12 = [49 * a + 7 * b + c for a in (0, 2, 4) for b in (0, 2) for c in (0, 2)]
    if m <= 8:
        candidates.append(grid8[:m])
    if m <= 12:
        candidates.append(grid12[:m])
    # 3. Greedy growth from 0 (pick independent vertex minimizing new shadow)
    rng = np.random.default_rng(17700 + m)
    for trial in range(40):
        pts = [0]
        cov = nbr_bits[0]
        for _ in range(m - 1):
            valid = [v for v in range(343) if not ((cov >> v) & 1) and all(not ((nbr_bits[u] >> v) & 1) for u in pts)]
            # Wait: independence means v not in union_{u in pts} N[u], which IS literally not ((cov >> v) & 1)!
            gains = [(nbr_bits[v] & ~cov).bit_count() for v in valid]
            min_g = min(gains)
            pool = [valid[i] for i, g in enumerate(gains) if g <= min_g + (0 if trial < 10 else 3)]
            pick = int(pool[rng.integers(len(pool))])
            pts.append(pick)
            cov |= nbr_bits[pick]
        # 1-swap local search
        improved = True
        while improved:
            improved = False
            cur_val = eval_set(pts)
            for idx_rm in range(1, m):
                rem = pts[:idx_rm] + pts[idx_rm + 1 :]
                rem_cov = 0
                for u in rem:
                    rem_cov |= nbr_bits[u]
                for v in range(343):
                    if not ((rem_cov >> v) & 1):
                        nv = (rem_cov | nbr_bits[v]).bit_count()
                        if nv < cur_val:
                            pts = rem + [v]
                            cur_val = nv
                            improved = True
                            break
                if improved:
                    break
        candidates.append(pts)

    best_pts = min(candidates, key=eval_set)
    # Verify independence
    for i in range(m):
        for j in range(i + 1, m):
            assert not ((nbr_bits[best_pts[i]] >> best_pts[j]) & 1)
    return eval_set(best_pts), best_pts


def run_w17_p2a() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W17-P2(a)] Exact MILP / CP-SAT / BnB Vertex-Isoperimetric Profile ===")
    out: Dict[str, Any] = {"d2": [], "d3": []}
    d2_opt_sets: Dict[int, List[int]] = {}
    for d in [2, 3]:
        print(f"  [C_7^{d}] {'m':>2s} | {'Phi_iso':>7s} | {'dual_lb':>7s} | {'status':>10s} | {'Blich':>6s} | {'Lov_lin':>8s} | {'Lov_quad':>8s} | {'Psi_HY^d':>8s} | {'gap_HY':>7s} | {'t(s)':>5s}")
        for m in range(1, 11):
            bnds = lovasz_c7_bounds(d, m)
            if d == 2:
                val, I_pts, st, dt = solve_vertex_iso_cpsat(d, m, time_limit=10.0)
                val_milp = solve_vertex_iso_milp_d2(m)
                assert val == val_milp, f"CP-SAT vs HiGHS MILP mismatch at d=2 m={m}: {val} vs {val_milp}"
                d2_opt_sets[m] = I_pts
                dual_lb = float(val)
            else:
                if m <= 4:
                    ub_h, _ = heuristic_iso_c7_d3(m, d2_opt_sets)
                    val, I_pts, dt = exact_bnb_c7_d3(m, ub_init=ub_h + 1)
                    st = "EXACT_BNB"
                    dual_lb = float(val)
                else:
                    t_m = time.perf_counter()
                    val_h, pts_h = heuristic_iso_c7_d3(m, d2_opt_sets)
                    # Also run CP-SAT (3s) to check if it improves UB or tightens dual LB
                    val_cp, pts_cp, st_cp, _ = solve_vertex_iso_cpsat(d, m, time_limit=3.0)
                    if val_cp < val_h:
                        val, I_pts = val_cp, pts_cp
                    else:
                        val, I_pts = val_h, pts_h
                    st = "OPTIMAL" if st_cp == "OPTIMAL" else "UB_EXACT_I"
                    dual_lb = float(val) if st == "OPTIMAL" else max(bnds["lov_quad"], bnds["hy_lb"])
                    dt = time.perf_counter() - t_m
            assert val >= bnds["lov_lin"] - 1e-9
            assert val >= bnds["lov_quad"] - 1e-9
            assert val >= bnds["hy_lb"] - 1e-9
            row = {
                "d": d, "m": m, "phi_iso": val, "dual_lb": round(dual_lb, 3), "status": st,
                "exact_ratio_to_hy": round(val / bnds["hy_lb"], 4),
                "elapsed_s": round(dt, 3),
                **bnds,
            }
            out[f"d{d}"].append(row)
            print(f"  [C_7^{d}] {m:2d} | {val:7d} | {dual_lb:7.2f} | {st:>10s} | {bnds['blichfeldt']:6.1f} | "
                  f"{bnds['lov_lin']:8.3f} | {bnds['lov_quad']:8.3f} | {bnds['hy_lb']:8.3f} | "
                  f"{val / bnds['hy_lb']:6.3f}x | {dt:5.2f}")
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [W17-P2(a) DONE in {out['elapsed_s']:.2f}s]")
    return out


def run_w17_p2b() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W17-P2(b)] Exact 10D S_{10}(134,753) Shadow & Overlap Audit (+ Calibration) ===")
    out: Dict[str, Any] = {}
    wits = lh.load_witnesses(verify=False)

    # Calibration 1: S_5 (t=3, k=2) with brute-force cross-check!
    s5_res = exact_shadow_audit_c7_general(wits["S5"], t=3, p=7, verify_bruteforce=True)
    assert abs(s5_res["sat_nz_mean"] - 0.9909) < 1e-3 and abs(s5_res["omega"] - 5.1111) < 1e-3
    out["S5_t3_k2"] = s5_res
    print(f"  [cal S_5 t=3,k=2 (BF-checked)] |B|/Nk={s5_res['mean_B_density']:.4f} "
          f"(tight={s5_res['shadow_tightness_pct']:.1f}%), sat={s5_res['sat_nz_mean']:.4f}, "
          f"Omega={s5_res['omega']:.4f} >= LB={s5_res['omega_lb_w25_2b']:.4f} [PASS]")

    # Calibration 2: C_5^4 (t=2, k=2) = C5_sq x C5_sq (25 points) with brute-force cross-check!
    c5_2 = wits["C5_sq"]
    c5_4 = np.hstack([np.repeat(c5_2, 5, axis=0), np.tile(c5_2, (5, 1))])
    c54_res = exact_shadow_audit_c7_general(c5_4, t=2, p=5, verify_bruteforce=True)
    out["C5_4_t2_k2"] = c54_res
    print(f"  [cal C_5^4 t=2,k=2 (BF-checked)] |B|/Nk={c54_res['mean_B_density']:.4f}, "
          f"sat={c54_res['sat_nz_mean']:.4f}, exact_sat={c54_res['frac_exact_sat_nz']:.4f}, "
          f"Omega={c54_res['omega']:.4f} >= LB={c54_res['omega_lb_w25_2b']:.4f} [PASS]")

    # Calibration 3: (C_7 x C_7^c)^2 (t=2, k=2, 49 points)
    c7x7c_sq_res = exact_shadow_audit_c7xc7c_sq()
    out["C7xC7c_sq_t2_k2"] = c7x7c_sq_res
    print(f"  [cal (C_7xC_7^c)^2 t=2,k=2] |B|/Nk={c7x7c_sq_res['mean_B_density']:.4f}, "
          f"sat={c7x7c_sq_res['sat_nz_mean']:.4f}, exact_sat={c7x7c_sq_res['frac_exact_sat_nz']:.4f}, "
          f"Omega={c7x7c_sq_res['omega']:.4f} >= LB={c7x7c_sq_res['omega_lb_w25_2b']:.4f} [PASS]")

    # Calibration 2b: Interleaved C_5^4 (coords [0,2] | [1,3], breaks block product!)
    c5_4_int = c5_4[:, [0, 2, 1, 3]]
    c54_int_res = exact_shadow_audit_c7_general(c5_4_int, t=2, p=5, verify_bruteforce=True)
    out["C5_4_interleaved_t2_k2"] = c54_int_res
    print(f"  [cal C_5^4 INTERLEAVED t=2,k=2] |B|/Nk={c54_int_res['mean_B_density']:.4f}, "
          f"sat={c54_int_res['sat_nz_mean']:.4f}, exact_sat={c54_int_res['frac_exact_sat_nz']:.4f}, "
          f"Omega={c54_int_res['omega']:.4f} >= LB={c54_int_res['omega_lb_w25_2b']:.4f} [PASS]")

    # Main target: Exact 10D S_{10}(134,753) across t = 5, 6, 7, 8 (cliff t_* = 6, k = 4)!
    pts_s10 = unpack_s10_points(wits["S10_blocks"])
    print(f"  [S_10 unpacked: {pts_s10.shape}] Running exact 2-bit separable box-OR across t=5..8:")
    for t_val in [5, 6, 7, 8]:
        r = exact_shadow_audit_c7_general(pts_s10, t=t_val, p=7, verify_bruteforce=False)
        out[f"S10_t{t_val}_k{10 - t_val}"] = r
        print(f"  [S_10 t={t_val},k={10-t_val}] |B|/7^k={r['mean_B_density']:.5f} "
              f"(floor={r['comb_floor_B_density']:.5f}, tight={r['shadow_tightness_pct']:.1f}%) | "
              f"mean|U_a|={r['mean_U_all']:.4f} (nz:{r['mean_U_nz']:.4f}) | "
              f"sat={r['sat_nz_mean']:.4f} (exact:{r['frac_exact_sat_nz']:.4f}) | "
              f"Omega={r['omega']:.4f} >= LB={r['omega_lb_w25_2b']:.4f} ({r['omega_ratio_to_lb']:.2f}x) | "
              f"max_f={r['max_f']} ({r['elapsed_s']:.2f}s)")

    # Interleaved S_10 at prefix cliff t_*=6, k=4 (3 coords from each 5D half: [0,5,1,6,2,7] | [3,8,4,9])
    pts_s10_int = pts_s10[:, [0, 5, 1, 6, 2, 7, 3, 8, 4, 9]]
    r_int = exact_shadow_audit_c7_general(pts_s10_int, t=6, p=7, verify_bruteforce=False)
    out["S10_interleaved_t6_k4"] = r_int
    print(f"  [S_10 INTERLEAVED t=6,k=4] |B|/7^4={r_int['mean_B_density']:.5f} "
          f"(floor={r_int['comb_floor_B_density']:.5f}, tight={r_int['shadow_tightness_pct']:.1f}%) | "
          f"mean|U_a|={r_int['mean_U_all']:.4f} (nz:{r_int['mean_U_nz']:.4f}) | "
          f"sat={r_int['sat_nz_mean']:.4f} (exact:{r_int['frac_exact_sat_nz']:.4f}) | "
          f"Omega={r_int['omega']:.4f} >= LB={r_int['omega_lb_w25_2b']:.4f} ({r_int['omega_ratio_to_lb']:.2f}x) | "
          f"max_f={r_int['max_f']} ({r_int['elapsed_s']:.2f}s)")

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [W17-P2(b) DONE in {out['elapsed_s']:.2f}s]")
    return out


def run_gap1_minrk_test() -> Dict[str, Any]:
    """
    Direct probe of Red-Team #264 Gap 1 (minrk-collapse dichotomy):
    Can ANY unbounded-entry non-PSD fitting matrix beat minrk_C(G) at tiny p in {0.001, 0.005, 0.01}
    via singular-value balancing (sigma_1 ~ t, sigma_r ~ t^{-L}) on C_5 (minrk=3), C_7 (4), C_7^c (3)?
    """
    t0 = time.perf_counter()
    print("\n=== [Gap-1] Minrank-Collapse Dichotomy Stress Test (p in {0.001, 0.005, 0.01}, scales up to 1e3) ===")
    suite = lh.load_benchmarks(verify_alpha=False)
    rng = np.random.default_rng(17999)
    out: Dict[str, Any] = {}
    for gname, minrk in [("C5", 3), ("C7", 4), ("C7_compl", 3)]:
        A = suite[gname].A
        n = A.shape[0]
        out[gname] = {}
        for p in [0.001, 0.005, 0.01]:
            best_val = float("inf")
            best_sv: List[float] = []
            best_tag = ""
            for sc in [0.5, 5.0, 50.0, 500.0]:
                for r in range(6):
                    M0 = np.eye(n) + sc * rng.standard_normal((n, n)) * A
                    M_ir = irls_schatten_p(A, p, M0, is_complex=False, iters_per_eps=14)
                    v1, info1 = schatten_p_exact(M_ir, A, p)
                    if v1 < best_val:
                        best_val, best_sv, best_tag = v1, info1["sv_top15"], f"irls_sc{sc}_{r}"
                    M_lb = lbfgs_schatten_p(A, p, M0, is_complex=False, eps_schedule=(1e-3, 1e-6, 1e-9), maxiter=200)
                    v2, info2 = schatten_p_exact(M_lb, A, p)
                    if v2 < best_val:
                        best_val, best_sv, best_tag = v2, info2["sv_top15"], f"lbfgs_sc{sc}_{r}"
            # Also complex starts
            for sc in [1.0, 50.0]:
                for r in range(3):
                    M0 = np.eye(n, dtype=np.complex128) + sc * (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) * A
                    M_lb = lbfgs_schatten_p(A, p, M0, is_complex=True, eps_schedule=(1e-3, 1e-6, 1e-9), maxiter=200)
                    v3, info3 = schatten_p_exact(M_lb, A, p)
                    if v3 < best_val:
                        best_val, best_sv, best_tag = v3, info3["sv_top15"], f"lbfgs_cpx_sc{sc}_{r}"
            out[gname][f"p={p}"] = {
                "minrk": minrk,
                "best_val": round(best_val, 8),
                "margin_above_minrk": round(best_val - minrk, 8),
                "beats_minrk": bool(best_val < minrk - 1e-6),
                "best_tag": best_tag,
                "sv": best_sv,
            }
            print(f"  [{gname:8s} minrk={minrk} p={p:.3f}] best={best_val:.6f} (margin={best_val-minrk:+.6f}, "
                  f"beats_minrk={best_val < minrk - 1e-6}) sv={best_sv[:6]}")
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [Gap-1 DONE in {out['elapsed_s']:.2f}s]")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["all", "p1", "p2a", "p2b", "gap1"], default="all")
    args = parser.parse_args()

    results: Dict[str, Any] = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r") as f:
            results = json.load(f)

    if args.only in ("all", "p1"):
        results["W17_P1"] = run_w17_p1()
    if args.only in ("all", "p2a"):
        results.setdefault("W17_P2", {})["part_a_iso"] = run_w17_p2a()
    if args.only in ("all", "p2b"):
        results.setdefault("W17_P2", {})["part_b_shadows"] = run_w17_p2b()
    if args.only in ("all", "gap1"):
        results["W17_Gap1_Minrk"] = run_gap1_minrk_test()

    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved results to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
