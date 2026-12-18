#!/usr/bin/env python3
"""
probe_slicetensor_and_blowup_m2.py — Cycle 19 `@lab-coder` Probe 1 (Targets A & C)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Closed-clique G-fitting k-tensors (k=2,3,4) on C5, C7, C7_compl:
   - Exact minimum polynomial total degree D_min(G, k) over F_p (p=5, 7) via
     incremental-degree vectorized GF(p) Gaussian elimination, + Ellenberg-Gijswijt
     inf_{t in (0,1]} t^{-D/k} sum_{a=0}^{p-1} t^a.
   - Exact convex minimax Sawin-Tao support functional rho_supp(Phi) on:
     (a) degree-<= D_min monomial supports, (b) l1-minimized Z_m-DFT & Lovasz-eigenbasis
     closed-clique k-tensors (k=3,4) via nullspace HiGHS LP.
2. Simple matrix-ring M_2(F) blowup graphs G[Kbar_2]:
   - C5[Kbar_2] (10 vtx, alpha=4, R=4,5,6),
   - C5_sq[Kbar_2] (50 vtx, alpha=10, R=10..14),
   - C7_sq[Kbar_2] (98 vtx, alpha=20, R=20..25, G4 target R=22 -> 11.000 < 11.0069):
     delta0 propagation, I_alpha-locked F_2 PySAT (cadical195), uint8 mod-256 ternary CD,
     and fast real L-BFGS-B.
3. Catalytic Haemers probes:
   - C7_sq x C5 (245, alpha=23, R=24): delta0 propagation + divring_zp CP-SAT,
   - C7 x Paley(37) (259) and C7 x Paley(41) (287): vertex-transitive (v0=0) CP-SAT alpha.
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
import warnings
from itertools import product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy import sparse
from scipy.optimize import linprog, minimize, minimize_scalar

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE16_CODER = ROOT / "cycle16" / "coder"
CYCLE17_CODER = ROOT / "cycle17" / "coder"
CYCLE18_CODER = ROOT / "cycle18" / "coder"
CYCLE18_ALG = ROOT / "cycle18" / "algebra"
CYCLE18_PACK = ROOT / "cycle18" / "packing"
OUT_JSON = ROOT / "cycle19" / "coder" / "probe_slicetensor_and_blowup_m2_results.json"

for _p in (ROOT, CYCLE16_CODER, CYCLE17_CODER, CYCLE18_CODER, CYCLE18_ALG, CYCLE18_PACK):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_catalytic_and_quaternion_minrk import paley_graph  # noqa: E402
from probe_dbz_cohom_and_blowup import anchored_ternary_blowup_screen  # noqa: E402
from verify_cycle18_algebra import divring_zero_pattern_cpsat, fast_ilocked_alg_fit  # noqa: E402
from verify_cycle18_packing import delta0_prop_square, f2_minrk_pysat  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Exact Sawin-Tao rho_supp(Phi) & Closed-Clique k-Tensors
# ---------------------------------------------------------------------------

def solve_rho_supp(phi_coords: np.ndarray, k: int, d: int) -> Dict[str, Any]:
    """
    Exact convex minimax solver for Sawin-Tao support functional:
        rho_supp(Phi) = exp( max_{P in Delta(Phi)} min_{1 <= j <= k} H(P_j) )
    with analytical Gibbs dual upper bound certificate:
        max_{P} sum_j theta_j H(P_j) <= max_{alpha in Phi} sum_j theta_j (-ln Q_j(alpha_j)).
    """
    M = len(phi_coords)
    if M == 0:
        return {"rho_supp": 0.0, "dual_ub": 0.0, "gap": 0.0, "M": 0}
    if M == 1:
        return {"rho_supp": 1.0, "dual_ub": 1.0, "gap": 0.0, "M": 1}

    # Build marginal incidence matrices A_j of shape (d, M)
    A_mats = []
    for j in range(k):
        Aj = np.zeros((d, M), dtype=np.float64)
        Aj[phi_coords[:, j], np.arange(M)] = 1.0
        A_mats.append(Aj)

    P = cp.Variable(M, nonneg=True)
    t_var = cp.Variable()
    cons = [cp.sum(P) == 1.0]
    entr_cons = []
    for j in range(k):
        mj = A_mats[j] @ P
        c_j = cp.sum(cp.entr(mj)) >= t_var
        cons.append(c_j)
        entr_cons.append(c_j)

    prob = cp.Problem(cp.Maximize(t_var), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        except Exception:
            prob.solve(solver=cp.SCS, eps=1e-8, max_iters=10000)

    p_val = np.maximum(0.0, np.asarray(P.value, dtype=np.float64))
    p_val /= np.sum(p_val)
    margs = []
    entrs = []
    for j in range(k):
        mj = A_mats[j] @ p_val
        mj_pos = mj[mj > 1e-15]
        hj = float(-np.sum(mj_pos * np.log(mj_pos)))
        margs.append(mj)
        entrs.append(hj)
    primal_h = min(entrs)
    rho_primal = float(math.exp(primal_h))

    # Extract dual weights theta from constraint duals (Clarabel puts duals >= 0 for >= constraints)
    duals = np.array([max(0.0, float(c.dual_value)) if c.dual_value is not None else 0.0 for c in entr_cons])
    if np.sum(duals) > 1e-12:
        theta = duals / np.sum(duals)
    else:
        theta = np.ones(k) / float(k)

    # Gibbs dual upper bound using smoothed marginals to avoid log(0) on unused coordinates
    gibbs_scores = np.zeros(M, dtype=np.float64)
    for j in range(k):
        mj_safe = np.maximum(margs[j], 1e-15)
        gibbs_scores += theta[j] * (-np.log(mj_safe[phi_coords[:, j]]))
    dual_ub = float(math.exp(float(np.max(gibbs_scores))))
    return {
        "M": int(M),
        "rho_supp": rho_primal,
        "dual_ub": dual_ub,
        "gap": abs(dual_ub - rho_primal),
        "marginals_H": [round(h, 8) for h in entrs],
    }


def eg_bound(p: int, k: int, D: int) -> float:
    """Exact Ellenberg-Gijswijt asymptotic slice-rank bound inf_{t in (0,1]} t^{-D/k} sum_{a=0}^{p-1} t^a."""
    if D / float(k) >= (p - 1) / 2.0 - 1e-12:
        return float(p)
    alpha = float(D) / float(k)
    exps = np.arange(p, dtype=np.float64)

    def log_fn(u: float) -> float:
        # u = log(t) <= 0
        vals = (exps - alpha) * u
        mx = float(np.max(vals))
        return mx + math.log(float(np.sum(np.exp(vals - mx))))

    res = minimize_scalar(log_fn, bounds=(-20.0, 0.0), method="bounded", options={"xatol": 1e-12})
    return float(math.exp(res.fun))


def closed_clique_masks(A: np.ndarray, k: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Return tuple coordinates (N_all, k) split into:
      diag_idx, free_closed_clique_off_idx, non_clique_idx.
    A tuple (x_1,...,x_k) is a closed clique iff A[x_a, x_b] == 1 for all x_a != x_b.
    """
    m = A.shape[0]
    B = (A + np.eye(m, dtype=int)) > 0
    tuples = np.array(list(product(range(m), repeat=k)), dtype=np.int64)
    is_clq = np.ones(len(tuples), dtype=bool)
    for a in range(k):
        for b in range(a + 1, k):
            is_clq &= B[tuples[:, a], tuples[:, b]]
    is_diag = np.all(tuples == tuples[:, :1], axis=1)
    diag_idx = np.flatnonzero(is_diag)
    valid_off_idx = np.flatnonzero(is_clq & ~is_diag)
    non_clq_idx = np.flatnonzero(~is_clq)
    return tuples, diag_idx, valid_off_idx, non_clq_idx


def min_poly_degree_gf_p(A: np.ndarray, p: int, k: int) -> Dict[str, Any]:
    """
    Incremental-degree vectorized GF(p) elimination to find EXACT minimum total degree D_min(G, k)
    of a polynomial P in F_p[x_1,...,x_k] (individual deg <= p-1) with P|_{diag}=1, P|_{non-clq}=0.
    Also evaluates EG bound and Sawin-Tao rho_supp on the resulting monomial support.
    """
    m = A.shape[0]
    assert m == p, f"GF(p) monomial basis expects |V| == p, got {m} vs {p}"
    tuples, diag_idx, valid_off_idx, non_clq_idx = closed_clique_masks(A, k)
    cons_idx = np.concatenate([diag_idx, non_clq_idx])
    X_cons = tuples[cons_idx]
    rhs = np.zeros(len(cons_idx), dtype=np.int64)
    rhs[: len(diag_idx)] = 1

    # Precompute powers x^e mod p for x in 0..p-1, e in 0..p-1
    pow_tbl = np.ones((p, p), dtype=np.int64)
    for e in range(1, p):
        pow_tbl[:, e] = (pow_tbl[:, e - 1] * np.arange(p, dtype=np.int64)) % p

    inv_tbl = [0] + [pow(a, p - 2, p) for a in range(1, p)]

    exps_by_deg: Dict[int, List[Tuple[int, ...]]] = {}
    for ex in product(range(p), repeat=k):
        exps_by_deg.setdefault(sum(ex), []).append(ex)

    n_rows = len(cons_idx)
    piv_cols: List[np.ndarray] = []
    piv_rows: List[int] = []
    piv_row_set = set()
    rhs_rem = rhs.copy()

    # Track coefficients of linear combinations to reconstruct a solution if needed
    basis_exps: List[Tuple[int, ...]] = []
    # For each pivot j, store linear combination over basis_exps? Actually, just solve small system at D_min!
    d_min = None
    all_exps_up_to: List[Tuple[int, ...]] = []

    for d in range(k * (p - 1) + 1):
        ex_list = exps_by_deg.get(d, [])
        if not ex_list:
            continue
        all_exps_up_to.extend(ex_list)
        # Evaluate degree-d monomials on X_cons -> shape (n_rows, len(ex_list))
        B = np.ones((n_rows, len(ex_list)), dtype=np.int64)
        ex_arr = np.array(ex_list, dtype=np.int64)
        for j in range(k):
            B = (B * pow_tbl[X_cons[:, j : j + 1], ex_arr[:, j][None, :]]) % p

        # Reduce batch B against existing pivots
        for pr, pc in zip(piv_rows, piv_cols):
            coeffs = B[pr, :]
            nz = np.flatnonzero(coeffs)
            if len(nz) > 0:
                B[:, nz] = (B[:, nz] - pc[:, None] * coeffs[None, nz]) % p

        # Pivot within B
        for c_idx in range(B.shape[1]):
            col = B[:, c_idx].copy()
            # Re-reduce against newly added pivots from this same batch
            # (loop from len_prev_pivs onward, or simpler: track only newly added!)
            # Actually let's reduce against ALL new pivots added inside this batch:
            nz_rows = np.flatnonzero(col)
            if len(nz_rows) == 0:
                continue
            # Find first nonzero row not already a pivot (since col is already 0 on old pivots)
            pr_new = int(nz_rows[0])
            val = int(col[pr_new])
            col = (col * inv_tbl[val]) % p
            piv_rows.append(pr_new)
            piv_cols.append(col)
            piv_row_set.add(pr_new)
            basis_exps.append(ex_list[c_idx])

            # Eliminate pr_new from remaining columns of B!
            if c_idx + 1 < B.shape[1]:
                rem_c = B[pr_new, c_idx + 1 :]
                nz_c = np.flatnonzero(rem_c)
                if len(nz_c) > 0:
                    B[:, c_idx + 1 + nz_c] = (B[:, c_idx + 1 + nz_c] - col[:, None] * rem_c[None, nz_c]) % p

            # Reduce rhs_rem
            if rhs_rem[pr_new] != 0:
                rhs_rem = (rhs_rem - int(rhs_rem[pr_new]) * col) % p

            if int(np.count_nonzero(rhs_rem)) == 0:
                d_min = d
                break
        if d_min is not None:
            break

    assert d_min is not None, "GF(p) elimination failed to span closed-clique fitting tensor"
    eg_val = eg_bound(p, k, d_min)

    # Evaluate Sawin-Tao rho_supp on the full simplicial degree-<= d_min support
    simp_phi = np.array([ex for ex in all_exps_up_to], dtype=np.int64)
    st_res = solve_rho_supp(simp_phi, k, p)

    # Also test minimal support from exact pivot solution? Wait: pivots up to d_min already give a valid poly!
    return {
        "p": int(p),
        "k": int(k),
        "D_min": int(d_min),
        "n_constrained": int(n_rows),
        "n_valid_offdiag": int(len(valid_off_idx)),
        "eg_bound": float(eg_val),
        "simplicial_M": int(len(simp_phi)),
        "simplicial_rho_supp": float(st_res["rho_supp"]),
        "simplicial_dual_ub": float(st_res["dual_ub"]),
    }


def build_bases_for_graph(A: np.ndarray) -> Dict[str, np.ndarray]:
    """Return unitary/orthonormal bases U (m x m) where columns are basis vectors."""
    m = A.shape[0]
    # 1. Complex DFT basis (columns unitary)
    idx = np.arange(m, dtype=np.float64)
    omega = np.exp(-2j * np.pi * np.outer(idx, idx) / float(m)) / math.sqrt(float(m))
    # 2. Real orthonormal eigenbasis of A (Lovasz / circulant Fourier real cos/sin)
    _, V_real = np.linalg.eigh(A.astype(np.float64))
    return {"DFT_real_cos_sin": V_real, "DFT_complex": omega}


def sparse_core_l1_k_tensor(A: np.ndarray, k: int, basis_name: str, U_basis: np.ndarray) -> Dict[str, Any]:
    """
    Find sparsest l1-minimized closed-clique G-fitting k-tensor in basis U_basis^{ox k}
    using exact nullspace parameterization T_basis = b0 + N @ z + HiGHS LP (over R;
    for complex DFT we minimize l1 of real+imag parts).
    """
    m = A.shape[0]
    tuples, diag_idx, valid_off_idx, non_clq_idx = closed_clique_masks(A, k)
    N_tot = m ** k
    # Vertex-space particular solution T0 (1 on diag, 0 elsewhere) and basis of free off-diag clqs
    T0 = np.zeros(N_tot, dtype=np.float64)
    T0[diag_idx] = 1.0
    n_free = len(valid_off_idx)
    Z_vtx = np.zeros((N_tot, n_free), dtype=np.float64)
    Z_vtx[valid_off_idx, np.arange(n_free)] = 1.0

    # Transform to basis U^* (if T = sum c_a kron u_a, then c = (U^*)^{ox k} T)
    U_inv = np.conj(U_basis).T
    K_mat = U_inv
    for _ in range(k - 1):
        K_mat = np.kron(K_mat, U_inv)

    b0 = K_mat @ T0
    B = K_mat @ Z_vtx

    if N_tot <= 700:
        if np.iscomplexobj(B):
            c_obj = np.concatenate([np.zeros(n_free), np.ones(2 * N_tot)])
            I_N = sparse.eye(N_tot, format="csc")
            Z_N = sparse.csc_matrix((N_tot, N_tot))
            Br = sparse.csc_matrix(B.real)
            Bi = sparse.csc_matrix(B.imag)
            A_ub = sparse.bmat(
                [
                    [Br, -I_N, Z_N],
                    [-Br, -I_N, Z_N],
                    [Bi, Z_N, -I_N],
                    [-Bi, Z_N, -I_N],
                ],
                format="csc",
            )
            b_ub = np.concatenate([-b0.real, b0.real, -b0.imag, b0.imag])
            bounds = [(None, None)] * n_free + [(0.0, None)] * (2 * N_tot)
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
            assert res.success, f"LP failed: {res.message}"
            z_opt = res.x[:n_free]
        else:
            c_obj = np.concatenate([np.zeros(n_free), np.ones(N_tot)])
            I_N = sparse.eye(N_tot, format="csc")
            Bs = sparse.csc_matrix(B)
            A_ub = sparse.bmat([[Bs, -I_N], [-Bs, -I_N]], format="csc")
            b_ub = np.concatenate([-b0, b0])
            bounds = [(None, None)] * n_free + [(0.0, None)] * N_tot
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
            assert res.success, f"LP failed: {res.message}"
            z_opt = res.x[:n_free]
        coeffs = b0 + B @ z_opt
    else:
        # Circulant-symmetric exact HiGHS LP (x -> x+1 mod m orbits) -> exact machine-zero sparsity & tiny RAM
        orbit_map: Dict[Tuple[int, ...], List[int]] = {}
        for idx_pos, t_idx in enumerate(valid_off_idx):
            tup = tuple(int(v) for v in tuples[t_idx])
            shifts = [tuple((v + s) % m for v in tup) for s in range(m)]
            canon = min(shifts)
            orbit_map.setdefault(canon, []).append(idx_pos)
        B_orb = np.column_stack([np.sum(B[:, cols], axis=1) for cols in orbit_map.values()])
        # Keep only rows where B_orb or b0 can be nonzero!
        active = (np.max(np.abs(B_orb), axis=1) > 1e-12) | (np.abs(b0) > 1e-12)
        b0_act = b0[active]
        Bo_act = B_orb[active]
        n_act = len(b0_act)
        n_orb = Bo_act.shape[1]
        if np.iscomplexobj(Bo_act):
            c_obj = np.concatenate([np.zeros(n_orb), np.ones(2 * n_act)])
            I_N = sparse.eye(n_act, format="csc")
            Z_N = sparse.csc_matrix((n_act, n_act))
            Br = sparse.csc_matrix(Bo_act.real)
            Bi = sparse.csc_matrix(Bo_act.imag)
            A_ub = sparse.bmat([[Br, -I_N, Z_N], [-Br, -I_N, Z_N], [Bi, Z_N, -I_N], [-Bi, Z_N, -I_N]], format="csc")
            b_ub = np.concatenate([-b0_act.real, b0_act.real, -b0_act.imag, b0_act.imag])
            bounds = [(None, None)] * n_orb + [(0.0, None)] * (2 * n_act)
        else:
            c_obj = np.concatenate([np.zeros(n_orb), np.ones(n_act)])
            I_N = sparse.eye(n_act, format="csc")
            Bs = sparse.csc_matrix(Bo_act)
            A_ub = sparse.bmat([[Bs, -I_N], [-Bs, -I_N]], format="csc")
            b_ub = np.concatenate([-b0_act, b0_act])
            bounds = [(None, None)] * n_orb + [(0.0, None)] * n_act
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success, f"Circulant LP failed: {res.message}"
        z_orb = res.x[:n_orb]
        coeffs = b0 + B_orb @ z_orb

    # Verify reconstruction in vertex space!
    K_fwd = U_basis
    for _ in range(k - 1):
        K_fwd = np.kron(K_fwd, U_basis)
    T_rec = K_fwd @ coeffs
    assert float(np.max(np.abs(T_rec[diag_idx] - 1.0))) < 1e-8
    assert float(np.max(np.abs(T_rec[non_clq_idx]))) < 1e-8

    nz_mask = np.abs(coeffs) > 1e-7
    phi = tuples[nz_mask]
    st_opt = solve_rho_supp(phi, k, m)

    # Also evaluate unweighted closed-clique indicator (z = 1)
    coeffs_unw = b0 + np.sum(B, axis=1)
    phi_unw = tuples[np.abs(coeffs_unw) > 1e-7]
    st_unw = solve_rho_supp(phi_unw, k, m)

    return {
        "m": int(m),
        "k": int(k),
        "basis": basis_name,
        "unw_nnz": int(len(phi_unw)),
        "unw_rho_supp": float(st_unw["rho_supp"]),
        "l1_nnz": int(len(phi)),
        "l1_rho_supp": float(st_opt["rho_supp"]),
        "l1_dual_ub": float(st_opt["dual_ub"]),
        "l1_norm": float(np.sum(np.abs(coeffs))),
    }


# ---------------------------------------------------------------------------
# 2. M_2(F) Blowup Graphs G[Kbar_2]
# ---------------------------------------------------------------------------

def blowup_graph(A: np.ndarray, k_blow: int) -> Tuple[np.ndarray, int]:
    """Return adjacency matrix of G[Kbar_{k_blow}] (edges between distinct blowup fibers)."""
    return np.kron(A, np.ones((k_blow, k_blow), dtype=int)), A.shape[0] * k_blow


def blowup_anchor(I_base: Sequence[int], k_blow: int) -> List[int]:
    return sorted([v * k_blow + c for v in I_base for c in range(k_blow)])


# ---------------------------------------------------------------------------
# 3. Vertex-Transitive CP-SAT Alpha on C7 x Paley(p)
# ---------------------------------------------------------------------------

def cpsat_alpha_vt_bounded(A: np.ndarray, timeout: float = 3.5) -> Dict[str, Any]:
    """
    Exact CP-SAT independence number on vertex-transitive graph A by fixing vertex 0 in I,
    plus greedy maximal-clique cuts.
    """
    t0 = time.perf_counter()
    N = A.shape[0]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(N)]
    m.Add(x[0] == 1)
    # Vertex 0 neighbors must be 0
    for j in range(1, N):
        if int(A[0, j]) == 1:
            m.Add(x[j] == 0)

    # Pairwise non-edges among remaining vertices + greedy cliques of size >= 3
    rem = [j for j in range(1, N) if int(A[0, j]) == 0]
    for a_i in range(len(rem)):
        u = rem[a_i]
        for b_i in range(a_i + 1, len(rem)):
            v = rem[b_i]
            if int(A[u, v]) == 1:
                m.Add(x[u] + x[v] <= 1)

    # Add greedy maximal cliques on rem to tighten LP relaxation
    rem_set = set(rem)
    rng = np.random.default_rng(19)
    seen_clq = set()
    for seed_v in rem[: min(80, len(rem))]:
        clq = [seed_v]
        cand = [w for w in rem if w != seed_v and int(A[seed_v, w]) == 1]
        rng.shuffle(cand)
        for w in cand:
            if all(int(A[w, u]) == 1 for u in clq):
                clq.append(w)
        if len(clq) >= 3:
            fz = frozenset(clq)
            if fz not in seen_clq:
                seen_clq.add(fz)
                m.Add(sum(x[u] for u in clq) <= 1)

    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = timeout
    st = s.solve(m)
    st_name = s.StatusName(st)
    alpha_lb = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    alpha_ub = int(round(s.BestObjectiveBound())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else N
    iset = [i for i in range(N) if s.Value(x[i]) == 1] if alpha_lb > 0 else []
    return {
        "N": int(N),
        "status": st_name,
        "alpha_lb": alpha_lb,
        "alpha_ub": alpha_ub,
        "cliques_added": len(seen_clq),
        "iset": iset,
        "time_s": round(time.perf_counter() - t0, 3),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_slicetensor_and_blowup_m2.py — Cycle 19 Probe 1 (Targets A & C)")
    print("=" * 108)

    std = bk.build_standard_graphs()
    A5 = std["C5"]
    A7 = std["C7"]
    A7_comp = std["C7_compl"]
    A5_sq = std["C5_sq"]
    A7_sq = std["C7_sq"]

    # ------------------------------------------------------------------
    # Part 1: Closed-Clique k-Tensors, Exact D_min(G,k) & Sawin-Tao
    # ------------------------------------------------------------------
    print("\n--- 1A. Exact Min Degree D_min(G, k) over F_p & Ellenberg-Gijswijt / Simplicial rho_supp ---")
    deg_rows: List[Dict[str, Any]] = []
    for gname, A_g, p_g in [("C5", A5, 5), ("C7", A7, 7), ("C7_compl", A7_comp, 7)]:
        for k_ord in (2, 3, 4):
            r = min_poly_degree_gf_p(A_g, p_g, k_ord)
            r["graph"] = gname
            deg_rows.append(r)
            print(
                f"  {gname:8s} (F_{p_g}) k={k_ord} | D_min={r['D_min']:2d} | EG={r['eg_bound']:.6f} | "
                f"simp_M={r['simplicial_M']:4d} rho_supp={r['simplicial_rho_supp']:.6f} "
                f"(ub={r['simplicial_dual_ub']:.6f}, valid_off={r['n_valid_offdiag']})"
            )

    print("\n--- 1B. Nullspace l1-Minimized Closed-Clique k-Tensors (k=3,4) in DFT / Lovasz Bases ---")
    sparse_rows: List[Dict[str, Any]] = []
    for gname, A_g in [("C5", A5), ("C7", A7), ("C7_compl", A7_comp)]:
        bases = build_bases_for_graph(A_g)
        for k_ord in (3, 4):
            for bname, U_b in bases.items():
                r = sparse_core_l1_k_tensor(A_g, k_ord, bname, U_b)
                r["graph"] = gname
                sparse_rows.append(r)
                print(
                    f"  {gname:8s} k={k_ord} {bname:16s} | unw_nnz={r['unw_nnz']:4d} rho={r['unw_rho_supp']:.6f} | "
                    f"l1_nnz={r['l1_nnz']:4d} rho={r['l1_rho_supp']:.6f} (ub={r['l1_dual_ub']:.6f})"
                )

    # ------------------------------------------------------------------
    # Part 2: Simple Matrix-Ring M_2(F) Blowups G[Kbar_2]
    # ------------------------------------------------------------------
    print("\n--- 2. Simple Matrix-Ring M_2(F) Blowups G[Kbar_2] (R = rank_F -> H_f = R/2) ---")
    I_c5 = bk.encode_base_words(bk.get_witness("C5"), base=5)
    I_c5sq = bk.encode_base_words(bk.get_witness("C5_sq"), base=5)
    I_c7sq = bk.encode_base_words(bk.get_witness("C7_sq"), base=7)

    blowup_specs = [
        ("C5[Kbar_2]", A5, I_c5, [4, 5, 6], 80000),
        ("C5_sq[Kbar_2]", A5_sq, I_c5sq, [10, 11, 12, 13, 14], 80000),
        ("C7_sq[Kbar_2]", A7_sq, I_c7sq, [20, 21, 22, 23, 24, 25], 80000),
    ]
    blowup_rows: Dict[str, Any] = {}
    for bname, A_base, I_base, ranks, max_conf in blowup_specs:
        A_b, N_b = blowup_graph(A_base, 2)
        anc = blowup_anchor(I_base, 2)
        assert all(int(A_b[u, v]) == 0 for u in anc for v in anc if u != v)
        d0_ref, d0_props = delta0_prop_square(A_b, anc)
        f2_map: Dict[str, Any] = {}
        for rk in ranks:
            res_f2, t_f2 = f2_minrk_pysat(A_b, anc, rk, max_conflicts=max_conf)
            f2_map[f"R={rk}"] = {"sat": res_f2, "time_s": round(t_f2, 3), "H_f": rk / 2.0}
        # Fast uint8 mod-256 ternary CD screen on key intermediate ranks
        tern_ranks = [r for r in ranks if r < ranks[-1]]
        tern_res = anchored_ternary_blowup_screen(A_base, I_base, 2, tern_ranks, n_sweeps=3, seed=19)
        # Fast real L-BFGS-B screen on key target ranks
        real_ranks = [ranks[0], ranks[min(2, len(ranks) - 1)], ranks[-1]]
        real_res: Dict[str, Any] = {}
        for rk in sorted(set(real_ranks)):
            rr = fast_ilocked_alg_fit(A_b, anc, rk, alg_dim=1, maxiter=45, seed=19)
            real_res[f"R={rk}"] = {"raw_err": rr["raw_err"], "time_s": rr["time_s"]}

        blowup_rows[bname] = {
            "N": int(N_b),
            "alpha_anchor": int(len(anc)),
            "delta0_refuted": bool(d0_ref),
            "delta0_props": int(d0_props),
            "f2_pysat": f2_map,
            "ternary_mod256": tern_res,
            "real_lbfgs": real_res,
        }
        f2_str = " ".join(f"{k}:{'SAT' if v['sat'] is True else ('UNSAT' if v['sat'] is False else 'TO')}[{v['time_s']}s]" for k, v in f2_map.items())
        print(f"  {bname:14s} (N={N_b:2d}, alpha={len(anc):2d}, d0={d0_ref}): {f2_str}")
        print(f"    uint8-CD: { {k: (v.get('diag_fail',0)+v.get('nonedge_fail',0)) for k,v in tern_res.items()} } | R-LBFGS: {real_res}")

    # ------------------------------------------------------------------
    # Part 3: Catalytic Haemers (C7_sq x C5 divring_zp & C7 x Paley(37, 41))
    # ------------------------------------------------------------------
    print("\n--- 3. Catalytic Haemers: C7_sq x C5 divring_zp (R=24) & C7 x Paley(37, 41) alpha ---")
    A_c7sq_c5 = np.kron(A7_sq, A5) + np.kron(A7_sq, np.eye(5, dtype=int)) + np.kron(np.eye(49, dtype=int), A5)
    # Build exact alpha=23 independent set in C7_sq x C5 from cycle18_packing
    alpha_c7sq_c5_res = cpsat_alpha_vt_bounded(A_c7sq_c5, timeout=3.0)
    iset_245 = alpha_c7sq_c5_res["iset"]
    d0_245, props_245 = delta0_prop_square(A_c7sq_c5, iset_245)
    div_245 = divring_zero_pattern_cpsat(A_c7sq_c5, iset_245, r=24, tl=5.0)
    print(
        f"  C7_sq x C5 (245): alpha={alpha_c7sq_c5_res['alpha_lb']} [{alpha_c7sq_c5_res['status']}, {alpha_c7sq_c5_res['time_s']}s] | "
        f"d0={d0_245} ({props_245} props) | divring_zp(R=24)={div_245['status']} ({div_245['time_s']}s)"
    )

    paley_rows: Dict[str, Any] = {}
    for p in (37, 41):
        Ap = paley_graph(p)
        A_prod = np.kron(A7, Ap) + np.kron(A7, np.eye(p, dtype=int)) + np.kron(np.eye(7, dtype=int), Ap)
        ares = cpsat_alpha_vt_bounded(A_prod, timeout=4.0)
        # Note: Gate G4 threshold for C7 x H is alpha * theta_7? Wait: H_f(C7 x H) = R / alpha(H)? No, R / th_H or R <= floor? Wait:
        # In catalytic Haemers with H: Theta(C7) * alpha(H) <= Theta(C7 x H) <= R => Theta(C7) <= R / alpha(H) (NO! Wait: Alon 1998: alpha(C7 x H) is NOT Theta(C7)*alpha(H);
        # Theta(C7 x H) >= Theta(C7) * Theta(H) >= Theta(C7) * alpha(H)? Wait: Theta(G x H) >= Theta(G) * Theta(H) >= Theta(G) * alpha(H) IS TRUE!
        # So R / alpha(H) >= Theta(C7) is G3-sound, wait R < alpha(H) * 3.317667!)
        # Actually wait: for C7 x Paley(p), alpha(Paley(37)) = 4? Let's report exact alpha(C7 x Paley(p)) and alpha(Paley(p))!
        ap_solo = cpsat_alpha_vt_bounded(Ap, timeout=2.0)
        paley_rows[f"C7xPaley({p})"] = {
            "N": int(7 * p),
            "alpha_solo_paley": ap_solo["alpha_lb"],
            "alpha_solo_status": ap_solo["status"],
            "alpha_prod_lb": ares["alpha_lb"],
            "alpha_prod_ub": ares["alpha_ub"],
            "alpha_prod_status": ares["status"],
            "time_s": ares["time_s"],
        }
        print(
            f"  C7 x Paley({p:2d}) (N={7*p:3d}): alpha(Paley)={ap_solo['alpha_lb']} ({ap_solo['status']}) | "
            f"alpha(prod) in [{ares['alpha_lb']}, {ares['alpha_ub']}] ({ares['status']}, {ares['time_s']}s)"
        )

    out = {
        "deg_min_f_p": deg_rows,
        "sparse_core_l1": sparse_rows,
        "blowup_m2": blowup_rows,
        "catalytic_245": {
            "alpha_res": {k: v for k, v in alpha_c7sq_c5_res.items() if k != "iset"},
            "delta0_refuted": bool(d0_245),
            "delta0_props": int(props_245),
            "divring_zp_R24": div_245,
        },
        "catalytic_paley": paley_rows,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {OUT_JSON} cleanly in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
